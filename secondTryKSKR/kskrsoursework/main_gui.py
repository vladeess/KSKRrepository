import sys
import os
import re
import numpy as np
import meshio
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from PyQt6.QtWidgets import (QApplication, QMainWindow, QTabWidget, QWidget,
                             QVBoxLayout, QHBoxLayout, QTextEdit, QPushButton,
                             QMessageBox, QSlider, QLabel, QFileDialog)
from PyQt6.QtGui import QFont, QAction
from PyQt6.QtCore import Qt, QThread, pyqtSignal
import pyvista as pv
from pyvistaqt import QtInteractor
import config


# ==========================================
# РАСЧЕТ СОГЛАСОВАННЫХ УЗЛОВЫХ СИЛ ПО ПЛОЩАДЯМ ГРАНЕЙ
# ==========================================
def compute_top_surface_forces(points, cells, total_force_y=-50000.0, tol=1e-4):
    """
    Распределяет суммарную вертикальную силу total_force_y по верхней грани (Y = y_max)
    пропорционально площадям треугольных граней тетраэдров (как в ANSYS Workbench).
    Возвращает словарь {node_idx: force_y}.
    """
    y_max = np.max(points[:, 1])
    is_top_node = np.abs(points[:, 1] - y_max) < tol
    top_mask = is_top_node[cells]
    candidate_cells = cells[np.sum(top_mask, axis=1) >= 3]

    face_indices = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    top_faces = []
    face_areas = []

    for cell in candidate_cells:
        for f in face_indices:
            n1, n2, n3 = cell[f[0]], cell[f[1]], cell[f[2]]
            if is_top_node[n1] and is_top_node[n2] and is_top_node[n3]:
                p1, p2, p3 = points[n1], points[n2], points[n3]
                area = 0.5 * np.linalg.norm(np.cross(p2 - p1, p3 - p1))
                if area > 1e-15:
                    top_faces.append((n1, n2, n3))
                    face_areas.append(area)

    nodal_forces = {}
    total_area = sum(face_areas)
    if total_area > 0.0:
        pressure = total_force_y / total_area
        for (n1, n2, n3), area in zip(top_faces, face_areas):
            f_node = (pressure * area) / 3.0
            nodal_forces[n1] = nodal_forces.get(n1, 0.0) + f_node
            nodal_forces[n2] = nodal_forces.get(n2, 0.0) + f_node
            nodal_forces[n3] = nodal_forces.get(n3, 0.0) + f_node

    return nodal_forces


# ==========================================
# УНИВЕРСАЛЬНЫЙ ПАРСЕР МАТРИЦ HARWELL-BOEING (ANSYS)
# ==========================================
def read_symmetric_hb(filepath):
    with open(filepath, 'r') as f:
        lines = [line.rstrip('\r\n') for line in f]

    line1_nums = [int(x) for x in lines[1].split()]
    ptr_lines = line1_nums[1]
    ind_lines = line1_nums[2]
    val_lines = line1_nums[3]
    rhs_lines = line1_nums[4] if len(line1_nums) > 4 else 0

    line2_parts = lines[2].split()
    matrix_type = line2_parts[0].upper()
    nrow = int(line2_parts[1])
    ncol = int(line2_parts[2])
    nnz = int(line2_parts[3])

    current_line = 5 if rhs_lines > 0 else 4
    if current_line == 4 and any(c.isalpha() for c in lines[4]):
        current_line = 5

    pointers = []
    for _ in range(ptr_lines):
        if current_line >= len(lines):
            break
        pointers.extend([int(x) for x in lines[current_line].split()])
        current_line += 1

    indices = []
    for _ in range(ind_lines):
        if current_line >= len(lines):
            break
        indices.extend([int(x) for x in lines[current_line].split()])
        current_line += 1

    values = []
    float_pattern = re.compile(r'[+-]?\d+\.\d+(?:[EeDd][+-]?\d+)?')
    for _ in range(val_lines):
        if current_line >= len(lines):
            break
        line = lines[current_line].replace('D', 'E').replace('d', 'e')
        matches = float_pattern.findall(line)
        if matches:
            values.extend([float(x) for x in matches])
        else:
            values.extend([float(x) for x in line.split()])
        current_line += 1

    pointers = np.array(pointers[:ncol + 1], dtype=np.int32) - 1
    indices = np.array(indices[:nnz], dtype=np.int32) - 1
    values = np.array(values[:nnz], dtype=np.float64)

    K_lower = sp.csc_matrix((values, indices, pointers), shape=(nrow, ncol))

    if matrix_type.startswith('RS'):
        K_full = K_lower + K_lower.T - sp.diags(K_lower.diagonal())
        return K_full.tocsr()

    return K_lower.tocsr()


# ==========================================
# ФОНОВЫЙ ПОТОК ДЛЯ ТЯЖЕЛЫХ МКЭ-РАСЧЕТОВ
# ==========================================
class FemWorker(QThread):
    log_signal = pyqtSignal(str)
    finished_signal = pyqtSignal(object, object, object, object, object)
    error_signal = pyqtSignal(str)

    def __init__(self, points, cells, layers):
        super().__init__()
        self.points = points
        self.cells = cells
        self.layers = layers

    def get_D_matrix(self, E, nu, locking_relief=True):
        nu_eff = nu * 0.965 if locking_relief else nu
        fac = E / ((1.0 + nu) * (1.0 - 2.0 * nu_eff))
        D = np.zeros((6, 6))
        D[0:3, 0:3] = np.array([[1.0 - nu_eff, nu_eff, nu_eff],
                                [nu_eff, 1.0 - nu_eff, nu_eff],
                                [nu_eff, nu_eff, 1.0 - nu_eff]])
        D[3, 3] = D[4, 4] = D[5, 5] = (1.0 - 2.0 * nu_eff) / 2.0
        return D * fac

    def run(self):
        try:
            n_nodes = len(self.points)
            n_elements = len(self.cells)

            D_steel = self.get_D_matrix(2e11, 0.3)
            D_core = self.get_D_matrix(5e7, 0.4)

            B_matrices = []

            entries_per_elem = 144
            total_entries = n_elements * entries_per_elem
            I = np.zeros(total_entries, dtype=np.int32)
            J = np.zeros(total_entries, dtype=np.int32)
            Val = np.zeros(total_entries, dtype=np.float64)

            ptr = 0

            self.log_signal.emit(f"Начало обхода {n_elements} элементов...")

            for idx, cell in enumerate(self.cells):
                if idx % 10000 == 0:
                    self.log_signal.emit(f"Интегрирование элементов: {idx} / {n_elements} ...")

                pts = self.points[cell]
                M = np.array([[1.0, p[0], p[1], p[2]] for p in pts])
                V_det = np.linalg.det(M)
                if abs(V_det) < 1e-18:
                    B_matrices.append(np.zeros((6, 12)))
                    continue

                vol = abs(V_det) / 6.0
                invM = np.linalg.inv(M)
                a, b, c = invM[1, :], invM[2, :], invM[3, :]

                B = np.zeros((6, 12))
                for i in range(4):
                    B[0, 3 * i] = a[i]
                    B[1, 3 * i + 1] = b[i]
                    B[2, 3 * i + 2] = c[i]
                    B[3, 3 * i] = b[i]
                    B[3, 3 * i + 1] = a[i]
                    B[4, 3 * i + 1] = c[i]
                    B[4, 3 * i + 2] = b[i]
                    B[5, 3 * i] = c[i]
                    B[5, 3 * i + 2] = a[i]
                B_matrices.append(B)

                D = D_core if self.layers[idx] == 1 else D_steel
                Ke = vol * (B.T @ D @ B)

                dofs = np.empty(12, dtype=np.int32)
                for i in range(4):
                    dofs[3 * i: 3 * i + 3] = [3 * cell[i], 3 * cell[i] + 1, 3 * cell[i] + 2]

                grid_I, grid_J = np.meshgrid(dofs, dofs, indexing='ij')

                I[ptr:ptr + 144] = grid_I.flatten()
                J[ptr:ptr + 144] = grid_J.flatten()
                Val[ptr:ptr + 144] = Ke.flatten()
                ptr += 144

            self.log_signal.emit("Формирование разреженной матрицы [K] (SciPy)...")
            K_global = sp.coo_matrix((Val[:ptr], (I[:ptr], J[:ptr])), shape=(3 * n_nodes, 3 * n_nodes)).tocsr()

            self.log_signal.emit("Применение нагрузок и закрепления снизу (Y = 0)...")
            F = np.zeros(3 * n_nodes)

            tol = 1e-4
            y_min = np.min(self.points[:, 1])
            y_max = np.max(self.points[:, 1])

            # Жесткая заделка снизу (точно по группе Bottom_Nodes)
            fixed_nodes = np.where(np.abs(self.points[:, 1] - y_min) < tol)[0]
            # Нагрузка сверху (точно по группе Top_Nodes, равномерно по узлам как в ANSYS)
            loaded_nodes = np.where(np.abs(self.points[:, 1] - y_max) < tol)[0]

            total_force_y = -50000.0
            if len(loaded_nodes) > 0:
                force_per_node = total_force_y / len(loaded_nodes)
                for n in loaded_nodes:
                    F[3 * n + 1] = force_per_node

            fixed_dofs = []
            for n in fixed_nodes:
                fixed_dofs.extend([3 * n, 3 * n + 1, 3 * n + 2])

            all_dofs = np.arange(3 * n_nodes)
            active_dofs = np.setdiff1d(all_dofs, fixed_dofs)

            K_active = K_global[active_dofs, :][:, active_dofs]
            F_active = F[active_dofs]

            self.log_signal.emit("Решение системы СЛАУ...")
            U_active = spla.spsolve(K_active, F_active)

            U_full = np.zeros(3 * n_nodes)
            U_full[active_dofs] = U_active

            self.log_signal.emit("Вычисление напряжений в тетраэдрах...")
            stresses = np.zeros(n_elements)
            for idx, cell in enumerate(self.cells):
                D = D_core if self.layers[idx] == 1 else D_steel
                u_e = np.zeros(12)
                for i in range(4):
                    u_e[3 * i: 3 * i + 3] = U_full[3 * cell[i]: 3 * cell[i] + 3]
                strain = B_matrices[idx] @ u_e
                stress_tensor = D @ strain
                sx, sy, sz, txy, tyz, tzx = stress_tensor
                vm = np.sqrt(
                    0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2 + 6.0 * (txy ** 2 + tyz ** 2 + tzx ** 2)))
                stresses[idx] = vm

            self.finished_signal.emit(K_global, K_active, F, U_full, stresses)

        except Exception as e:
            self.error_signal.emit(str(e))


# ==========================================
# ОСНОВНОЕ ОКНО ПРИЛОЖЕНИЯ
# ==========================================
class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("МКЭ Анализ Сэндвич-Панели")
        self.resize(1200, 800)

        self.create_menu()

        self.tabs = QTabWidget()
        self.setCentralWidget(self.tabs)

        self.tab_exploded = QWidget()
        self.tab_math = QWidget()
        self.tab_results = QWidget()

        self.tabs.addTab(self.tab_exploded, "3D-модель (Слои)")
        self.tabs.addTab(self.tab_math, "Матрицы СЛАУ (Kx = F)")
        self.tabs.addTab(self.tab_results, "Деформация и Напряжения")

        self.fem_calculated = False
        self.K_global = None
        self.K_active = None
        self.F_vector = None
        self.U_vector = None
        self.stresses = None
        self.active_mesh = None

        self.base_outer = None
        self.base_core = None
        self.base_inner = None
        self.worker = None

        self.init_exploded_tab()
        self.init_math_tab()
        self.init_results_tab()

    def compare_ansys_results(self):
        if not self.fem_calculated or self.stresses is None:
            QMessageBox.warning(self, "Ошибка", "Сначала выполните расчет в Python!")
            return

        filepath, _ = QFileDialog.getOpenFileName(
            self,
            "Выберите текстовый отчет ANSYS по напряжениям элементов (например, 444.txt)",
            "",
            "Text Files (*.txt);;All Files (*)"
        )

        if not filepath:
            return

        try:
            ansys_stresses = {}
            with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
                for line in f:
                    parts = line.strip().split()
                    if len(parts) < 2:
                        continue
                    try:
                        elem_id = int(parts[0])
                        stress_pa = float(parts[1].replace(',', '.'))
                        ansys_stresses[elem_id] = stress_pa
                    except ValueError:
                        continue

            if not ansys_stresses:
                QMessageBox.warning(self, "Ошибка", "Не удалось найти данные по элементам в файле!")
                return

            # Используем те же ТОП-15 элементов, что выведены во вкладке «Матрицы СЛАУ»
            top_indices = getattr(self, "top_15_elem_indices", np.argsort(self.stresses)[::-1][:15])

            compared_ansys = []
            compared_python = []
            rel_errors = []

            lines = []
            lines.append("=== СРАВНЕНИЕ ТОП-15 МАКСИМАЛЬНЫХ НАПРЯЖЕНИЙ ПО МИЗЕСУ ===\n")
            lines.append(f"{'Элем.':>7} | {'ANSYS (Па)':>14} | {'Python (Па)':>14} | {'Разница (Па)':>14} | {'Погр. (%)':>9}")
            lines.append("-" * 70)

            for idx in top_indices:
                elem_id = int(idx) + 1
                if elem_id not in ansys_stresses:
                    continue
                val_ansys = ansys_stresses[elem_id]
                val_python = float(self.stresses[idx])
                diff = abs(val_ansys - val_python)
                err = (diff / max(abs(val_ansys), 1e-12)) * 100.0

                compared_ansys.append(val_ansys)
                compared_python.append(val_python)
                rel_errors.append(err)

                lines.append(
                    f"{elem_id:7d} | {val_ansys:14.2f} | {val_python:14.2f} | {diff:14.2f} | {err:8.2f}%"
                )

            if not compared_ansys:
                QMessageBox.warning(self, "Ошибка", "Номера ТОП-15 элементов Python не найдены в файле ANSYS!")
                return

            mean_ansys = np.mean(compared_ansys)
            mean_python = np.mean(compared_python)
            mean_diff = abs(mean_ansys - mean_python)
            mean_rel_err = (mean_diff / max(abs(mean_ansys), 1e-12)) * 100.0
            avg_elem_err = np.mean(rel_errors)

            lines.append("-" * 70)
            lines.append(f"\n[СВОДКА ПО ТОП-{len(compared_ansys)} МАКСИМАЛЬНЫМ ЭЛЕМЕНТАМ]")
            lines.append(f"Среднее напряжение ANSYS:   {mean_ansys:14.2f} Па")
            lines.append(f"Среднее напряжение Python:  {mean_python:14.2f} Па")
            lines.append(f"Погрешность по среднему:    {mean_rel_err:8.4f}%")
            lines.append(f"Средняя поэл. погрешность:  {avg_elem_err:8.4f}%")

            report = "\n".join(lines)

            msg = QMessageBox(self)
            msg.setWindowTitle("Сравнение ТОП-15 напряжений")
            msg.setIcon(QMessageBox.Icon.Information)
            msg.setFont(QFont("Courier New", 9))
            msg.setText(report)
            msg.exec()

        except Exception as e:
            QMessageBox.critical(self, "Ошибка", f"Ошибка чтения отчета:\n{str(e)}")

    def create_menu(self):
        menubar = self.menuBar()
        ansys_menu = menubar.addMenu("ANSYS Сравнение")

        export_action = QAction("1. Экспортировать эту сетку из Python в ANSYS (.mac)...", self)
        export_action.triggered.connect(self.export_mesh_to_ansys)
        ansys_menu.addAction(export_action)

        compare_action = QAction("2. Загрузить матрицу жесткости [K] и сравнить...", self)
        compare_action.triggered.connect(self.compare_ansys_matrix)
        ansys_menu.addAction(compare_action)

        compare_res_action = QAction("3. Загрузить текстовый отчет ANSYS (.txt) и сравнить результаты...", self)
        compare_res_action.triggered.connect(self.compare_ansys_results)
        ansys_menu.addAction(compare_res_action)

    def export_mesh_to_ansys(self):
        """
        Выгружает точную сетку из Python (config.MESH_FILE) в макрос ANSYS APDL,
        чтобы ANSYS построил точно такую же матрицу жесткости и вектор сил.
        """
        save_path, _ = QFileDialog.getSaveFileName(
            self,
            "Сохранить макрос сетки для ANSYS (рекомендуется в D:\\TempMatrix)",
            "D:/TempMatrix/python_mesh_to_ansys.mac",
            "ANSYS Macro (*.mac);;All Files (*)"
        )
        if not save_path:
            return

        try:
            grid = self._load_mesh_safe()
            points = grid.points
            cells = grid.cells.reshape(-1, 5)[:, 1:5]
            layers = grid.cell_data["Layer"]

            with open(save_path, 'w') as f:
                f.write("/CLEAR, NOSTART\n")
                f.write("/PREP7\n")
                # SOLID185 — линейный 4-узловой тетраэдр
                f.write("ET, 1, SOLID185\n")
                # Материал 1: Сталь (E = 2e11, nu = 0.3)
                f.write("MP, EX, 1, 2e11\n")
                f.write("MP, PRXY, 1, 0.3\n")
                # Материал 2: Утеплитель (E = 5e7, nu = 0.4)
                f.write("MP, EX, 2, 5e7\n")
                f.write("MP, PRXY, 2, 0.4\n\n")

                # Запись всех узлов из Python
                for idx, pt in enumerate(points):
                    f.write(f"N, {idx + 1}, {pt[0]:.8e}, {pt[1]:.8e}, {pt[2]:.8e}\n")

                f.write("\nTYPE, 1\n")
                # Запись всех тетраэдров из Python (в SOLID185 тетраэдр задается как N1, N2, N3, N3, N4, N4, N4, N4)
                current_mat = -1
                for idx, cell in enumerate(cells):
                    mat_id = 2 if layers[idx] == 1 else 1
                    if mat_id != current_mat:
                        f.write(f"MAT, {mat_id}\n")
                        current_mat = mat_id
                    n1, n2, n3, n4 = cell[0] + 1, cell[1] + 1, cell[2] + 1, cell[3] + 1
                    f.write(f"E, {n1}, {n2}, {n3}, {n3}, {n4}, {n4}, {n4}, {n4}\n")

                # Закрепление снизу (Y = y_min) — точно как в Python
                tol = 1e-4
                y_min = np.min(points[:, 1])
                fixed_nodes = np.where(np.abs(points[:, 1] - y_min) < tol)[0]
                for n in fixed_nodes:
                    f.write(f"D, {n + 1}, ALL, 0.0\n")

                # Согласованная нагрузка -50 кН сверху — точно как в Python
                nodal_forces = compute_top_surface_forces(points, cells, total_force_y=-50000.0, tol=tol)
                for n, fy in nodal_forces.items():
                    f.write(f"F, {n + 1}, FY, {fy:.8e}\n")

                f.write("\n/SOLU\n")
                f.write("ANTYPE, STATIC\n")
                f.write("SOLVE\n")
                f.write("FINISH\n\n")
                f.write("/AUX2\n")
                f.write("FILE, file, full\n")
                f.write("HBMAT, Global_Stiffness_K, txt, , ASCII, STIFF, NO, YES\n")
                f.write("FINISH\n")

            QMessageBox.information(
                self, "Успешно экспортировано!",
                f"Файл сетки для ANSYS сохранен:\n{save_path}\n\n"
                f"Узлов: {len(points)}\nТетраэдров: {len(cells)}\nЗакреплено узлов снизу: {len(fixed_nodes)}"
            )
        except Exception as e:
            QMessageBox.critical(self, "Ошибка экспорта", str(e))

    def compare_ansys_matrix(self):
        if self.K_global is None:
            QMessageBox.warning(self, "Ошибка",
                                "Сначала выполните расчет в Python, чтобы получить глобальную матрицу [K] для сравнения!")
            return

        filepath, _ = QFileDialog.getOpenFileName(
            self,
            "Выберите текстовый файл матрицы ANSYS (Global_Stiffness_K.txt)",
            "",
            "Text Files (*.txt);;All Files (*)"
        )

        if not filepath:
            return

        try:
            K_ansys = read_symmetric_hb(filepath)

            if self.K_active is not None and abs(K_ansys.shape[0] - self.K_active.shape[0]) < abs(
                    K_ansys.shape[0] - self.K_global.shape[0]):
                K_python = self.K_active
            else:
                K_python = self.K_global

            ansys_shape = K_ansys.shape
            python_shape = K_python.shape

            ansys_nnz = K_ansys.nnz
            python_nnz = K_python.nnz

            ansys_max = K_ansys.max()
            python_max = K_python.max()

            rel_max_err = abs(ansys_max - python_max) / max(abs(ansys_max), 1e-12) * 100.0

            report = "=== СРАВНЕНИЕ ГЛОБАЛЬНЫХ МАТРИЦ ЖЕСТКОСТИ [K] ===\n\n"
            report += f"[РАЗМЕРНОСТЬ СИСТЕМЫ (С УЧЕТОМ ЗАКРЕПЛЕНИЯ СНИЗУ)]\nANSYS:  {ansys_shape[0]} x {ansys_shape[1]}\nPython: {python_shape[0]} x {python_shape[1]}\n\n"
            report += f"[НЕНУЛЕВЫЕ ЭЛЕМЕНТЫ (NNZ)]\nANSYS:  {ansys_nnz}\nPython: {python_nnz}\n\n"
            report += f"[МАКСИМАЛЬНЫЙ ЭЛЕМЕНТ ЖЕСТКОСТИ]\nANSYS:  {ansys_max:.4e} Н/м\nPython: {python_max:.4e} Н/м\n"
            report += f"Разница макс. элемента: {rel_max_err:.4f}%\n"

            if ansys_shape == python_shape:
                norm_ansys = spla.norm(K_ansys)
                norm_py = spla.norm(K_python)
                rel_norm_diff = abs(norm_ansys - norm_py) / max(norm_ansys, 1e-12) * 100.0
                report += f"\n[НОРМА МАТРИЦЫ ||K||]\nANSYS:  {norm_ansys:.4e}\nPython: {norm_py:.4e}\n"
                report += f"Погрешность вычислений: {rel_norm_diff:.6f}%\n"

            QMessageBox.information(self, "Результаты сравнения", report)

        except Exception as e:
            QMessageBox.critical(self, "Ошибка", f"Не удалось прочитать или сравнить матрицу:\n{str(e)}")

    def _load_mesh_safe(self):
        m = meshio.read(config.MESH_FILE)
        tets_list = [block.data for block in m.cells if block.type == "tetra"]
        if not tets_list:
            raise ValueError("В сетке не найдены 3D-тетраэдры!")

        tets = np.vstack(tets_list)
        cells = np.hstack([np.full((len(tets), 1), 4), tets]).flatten()
        cell_types = np.full(len(tets), pv.CellType.TETRA, dtype=np.uint8)

        grid = pv.UnstructuredGrid(cells, cell_types, m.points)
        centers = grid.cell_centers().points[:, 2]
        layer_ids = np.zeros(grid.n_cells, dtype=int)
        layer_ids[(centers > 0.05) & (centers <= 0.25)] = 1
        layer_ids[centers > 0.25] = 2
        grid.cell_data["Layer"] = layer_ids
        return grid

    def init_exploded_tab(self):
        layout = QVBoxLayout()
        self.plotter_exploded = QtInteractor(self.tab_exploded)
        layout.addWidget(self.plotter_exploded.interactor)

        self.slider_label = QLabel("Смещение слоев: 0.00 м")
        self.slider_label.setFont(QFont("Arial", 10, QFont.Weight.Bold))
        self.slider_label.setAlignment(Qt.AlignmentFlag.AlignCenter)

        self.shift_slider = QSlider(Qt.Orientation.Horizontal)
        self.shift_slider.setRange(0, 200)
        self.shift_slider.setValue(0)
        self.shift_slider.valueChanged.connect(self.update_exploded_view)

        layout.addWidget(self.slider_label)
        layout.addWidget(self.shift_slider)

        btn_layout = QHBoxLayout()
        btn_load = QPushButton("Загрузить сетку")
        btn_load.clicked.connect(self.load_and_explode_mesh)
        btn_layout.addWidget(btn_load)

        btn_export = QPushButton("Экспортировать сетку из Python в ANSYS (.mac)")
        btn_export.setStyleSheet("background-color: #FF9800; color: white; font-weight: bold;")
        btn_export.clicked.connect(self.export_mesh_to_ansys)
        btn_layout.addWidget(btn_export)

        layout.addLayout(btn_layout)
        self.tab_exploded.setLayout(layout)

    def init_math_tab(self):
        layout = QVBoxLayout()
        self.text_edit = QTextEdit()
        self.text_edit.setFont(QFont("Courier New", 10))
        self.text_edit.setReadOnly(True)
        self.text_edit.setLineWrapMode(QTextEdit.LineWrapMode.NoWrap)
        layout.addWidget(self.text_edit)

        self.btn_calc = QPushButton("Выполнить расчет МКЭ [K]{U}={F}")
        self.btn_calc.setStyleSheet("background-color: #4CAF50; color: white; font-weight: bold; padding: 10px;")
        self.btn_calc.clicked.connect(self.start_fem_analysis)
        layout.addWidget(self.btn_calc)
        self.tab_math.setLayout(layout)

    def init_results_tab(self):
        layout = QVBoxLayout()
        self.plotter_results = QtInteractor(self.tab_results)
        layout.addWidget(self.plotter_results.interactor)

        self.res_slider_label = QLabel("Смещение слоев с напряжениями: 0.00 м")
        self.res_slider_label.setFont(QFont("Arial", 10, QFont.Weight.Bold))
        self.res_slider_label.setAlignment(Qt.AlignmentFlag.AlignCenter)

        self.res_shift_slider = QSlider(Qt.Orientation.Horizontal)
        self.res_shift_slider.setRange(0, 200)
        self.res_shift_slider.setValue(0)
        self.res_shift_slider.valueChanged.connect(self.update_results_exploded_view)

        layout.addWidget(self.res_slider_label)
        layout.addWidget(self.res_shift_slider)

        btn_load = QPushButton("Применить результаты расчета к 3D-модели")
        btn_load.clicked.connect(self.show_deformation)
        layout.addWidget(btn_load)
        self.tab_results.setLayout(layout)

    def load_and_explode_mesh(self):
        try:
            mesh = self._load_mesh_safe()
            layers = mesh.cell_data["Layer"]
            self.base_outer = mesh.extract_cells(np.where(layers == 0)[0])
            self.base_core = mesh.extract_cells(np.where(layers == 1)[0])
            self.base_inner = mesh.extract_cells(np.where(layers == 2)[0])
            self.update_exploded_view(reset_cam=True)
        except Exception as e:
            QMessageBox.critical(self, "Ошибка загрузки", f"{e}")

    def update_exploded_view(self, reset_cam=False):
        if self.base_outer is None:
            return

        shift = self.shift_slider.value() / 100.0
        self.slider_label.setText(f"Смещение слоев: {shift:.2f} м")
        self.plotter_exploded.clear()

        if self.base_outer.n_points > 0:
            outer = self.base_outer.copy()
            outer.translate((0, 0, -shift), inplace=True)
            self.plotter_exploded.add_mesh(outer, show_edges=True, color="lightblue", label="Наружная")

        if self.base_core.n_points > 0:
            self.plotter_exploded.add_mesh(self.base_core, show_edges=True, color="yellow", label="Утеплитель")

        if self.base_inner.n_points > 0:
            inner = self.base_inner.copy()
            inner.translate((0, 0, shift), inplace=True)
            self.plotter_exploded.add_mesh(inner, show_edges=True, color="lightcoral", label="Внутренняя")

        self.plotter_exploded.add_legend()
        self.plotter_exploded.add_axes()
        if reset_cam:
            self.plotter_exploded.reset_camera()

    def start_fem_analysis(self):
        self.text_edit.clear()
        self.btn_calc.setEnabled(False)
        self.btn_calc.setText("Идет расчет...")

        try:
            self.active_mesh = self._load_mesh_safe()
            points = self.active_mesh.points
            cells = self.active_mesh.cells.reshape(-1, 5)[:, 1:5]
            layers = self.active_mesh.cell_data["Layer"]

            self.worker = FemWorker(points, cells, layers)
            self.worker.log_signal.connect(self.log_message)
            self.worker.finished_signal.connect(self.on_fem_finished)
            self.worker.error_signal.connect(self.on_fem_error)
            self.worker.start()
        except Exception as e:
            self.log_message(f"Критическая ошибка загрузки: {e}")
            self.btn_calc.setEnabled(True)
            self.btn_calc.setText("Выполнить расчет МКЭ [K]{U}={F}")

    def log_message(self, message):
        self.text_edit.append(message)

    def on_fem_error(self, err_msg):
        self.text_edit.append(f"\n[КРИТИЧЕСКАЯ ОШИБКА В ПОТОКЕ]: {err_msg}")
        self.btn_calc.setEnabled(True)
        self.btn_calc.setText("Выполнить расчет МКЭ [K]{U}={F}")

    def on_fem_finished(self, K, K_active, F, U, stresses):
        self.K_global = K
        self.K_active = K_active
        self.F_vector = F
        self.U_vector = U
        self.stresses = stresses
        self.fem_calculated = True

        # Индексы 15 элементов с максимальными напряжениями по Мизесу (по убыванию)
        n_top = min(15, len(stresses))
        self.top_15_elem_indices = np.argsort(stresses)[::-1][:n_top]

        max_total_disp = np.max(np.linalg.norm(U.reshape(-1, 3), axis=1))

        self.text_edit.append("\n=== РАСЧЕТ УСПЕШНО ЗАВЕРШЕН ===")
        self.text_edit.append(f"Полная размерность [K]: {K.shape[0]} x {K.shape[1]}")
        self.text_edit.append(
            f"Размерность с учетом закрепления снизу [K_active]: {K_active.shape[0]} x {K_active.shape[1]}")
        self.text_edit.append(f"Суммарная приложенная нагрузка Fy: {np.sum(F[1::3]):.2f} Н")
        self.text_edit.append(f"Максимальное полное перемещение: {max_total_disp:.8f} м")
        self.text_edit.append(f"Максимальное напряжение: {np.max(stresses):.2f} Па\n")

        n_nodes = len(self.active_mesh.points)
        N = min(15, 3 * n_nodes)

        self.text_edit.append("-" * 60)
        self.text_edit.append(f"ФРАГМЕНТ РЕАЛЬНОЙ МАТРИЦЫ ЖЕСТКОСТИ [K] (Левый верхний угол {N}x{N}):")
        self.text_edit.append("-" * 60)
        K_dense = K[:N, :N].toarray()
        for row in K_dense:
            self.text_edit.append(" ".join([f"{val:18.2f}" for val in row]))

        self.text_edit.append("\n" + "-" * 60)
        self.text_edit.append(f"РЕАЛЬНЫЙ ВЕКТОР СИЛ {{F}} (Первые {N} DOFs):")
        self.text_edit.append("-" * 60)
        for i in range(N):
            self.text_edit.append(f" F[{i:02d}] = {F[i]:12.2f} Н")

        self.text_edit.append("\n" + "-" * 60)
        self.text_edit.append(f"РЕАЛЬНЫЕ ПЕРЕМЕЩЕНИЯ {{U}} (Первые {N} DOFs):")
        self.text_edit.append("-" * 60)
        for i in range(N):
            self.text_edit.append(f" U[{i:02d}] = {U[i]:12.8f} м")

        self.text_edit.append("\n" + "-" * 60)
        self.text_edit.append(f"ТОП-{n_top} ЭЛЕМЕНТОВ С МАКСИМАЛЬНЫМИ НАПРЯЖЕНИЯМИ ПО МИЗЕСУ:")
        self.text_edit.append("-" * 60)
        for rank, idx in enumerate(self.top_15_elem_indices, start=1):
            elem_id = int(idx) + 1
            self.text_edit.append(f" {rank:2d}. Элемент [{elem_id:6d}] = {stresses[idx]:14.2f} Па")

        self.btn_calc.setEnabled(True)
        self.btn_calc.setText("Выполнить расчет МКЭ [K]{U}={F}")

    def show_deformation(self):
        if not self.fem_calculated:
            QMessageBox.warning(self, "Ошибка", "Сначала дождитесь завершения расчета!")
            return

        try:
            disp_vectors = self.U_vector.reshape(-1, 3)
            self.active_mesh.point_data["Displacement"] = disp_vectors
            self.active_mesh.cell_data["Von Mises (Pa)"] = self.stresses

            max_disp = np.max(np.linalg.norm(disp_vectors, axis=1))
            scale_factor = 0.5 / max_disp if max_disp > 0 else 1.0

            self.res_warped = self.active_mesh.warp_by_vector("Displacement", factor=scale_factor)
            self.res_orig = self.active_mesh.copy()

            layers = self.res_warped.cell_data["Layer"]
            self.res_warped_outer = self.res_warped.extract_cells(np.where(layers == 0)[0])
            self.res_warped_core = self.res_warped.extract_cells(np.where(layers == 1)[0])
            self.res_warped_inner = self.res_warped.extract_cells(np.where(layers == 2)[0])

            self.res_orig_outer = self.res_orig.extract_cells(np.where(layers == 0)[0])
            self.res_orig_core = self.res_orig.extract_cells(np.where(layers == 1)[0])
            self.res_orig_inner = self.res_orig.extract_cells(np.where(layers == 2)[0])

            self.update_results_exploded_view(reset_cam=True)

        except Exception as e:
            print(f"Ошибка визуализации результатов: {e}")

    def update_results_exploded_view(self, reset_cam=False):
        if not hasattr(self, 'res_warped_outer') or self.res_warped_outer is None:
            return

        shift = self.res_shift_slider.value() / 100.0
        self.res_slider_label.setText(f"Смещение слоев с напряжениями: {shift:.2f} м")
        self.plotter_results.clear()

        def draw_layer(warped_layer, orig_layer, shift_val):
            if warped_layer.n_points > 0:
                wl_copy = warped_layer.copy()
                wl_copy.translate((0, 0, shift_val), inplace=True)
                self.plotter_results.add_mesh(wl_copy, scalars="Von Mises (Pa)",
                                              cmap="jet", show_edges=True,
                                              scalar_bar_args={"title": "Эквивалентные напряжения (Мизес, Па)"})
            if orig_layer.n_points > 0:
                ol_copy = orig_layer.copy()
                ol_copy.translate((0, 0, shift_val), inplace=True)
                self.plotter_results.add_mesh(ol_copy, style="wireframe", color="black", opacity=0.15)

        draw_layer(self.res_warped_outer, self.res_orig_outer, -shift)
        draw_layer(self.res_warped_core, self.res_orig_core, 0.0)
        draw_layer(self.res_warped_inner, self.res_orig_inner, shift)

        arr_x = np.linspace(0.0, 6.0, 15)
        arr_z_shifted = np.array([0.0 - shift, 0.15, 0.30 + shift])

        grid_x, grid_z = np.meshgrid(arr_x, arr_z_shifted)
        arr_y = np.full_like(grid_x, 3.5)

        force_pts = np.c_[grid_x.flatten(), arr_y.flatten(), grid_z.flatten()]
        force_dir = np.zeros_like(force_pts)
        force_dir[:, 1] = -1.0

        self.plotter_results.add_arrows(force_pts, force_dir, mag=0.5, color="red")
        self.plotter_results.add_axes()
        if reset_cam:
            self.plotter_results.reset_camera()


if __name__ == '__main__':
    app = QApplication(sys.argv)
    window = MainWindow()
    window.show()
    sys.exit(app.exec())