import numpy as np
import meshio
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import config


def print_formatted_matrix(name, matrix):
    """Красивый вывод матриц в консоль для отчета"""
    print(f"\n--- {name} ({matrix.shape[0]}x{matrix.shape[1]}) ---")
    for row in matrix:
        print("  " + " ".join([f"{val:11.3E}" for val in row]))


def get_elasticity_matrix(E, nu):
    """Матрица упругости [D] (6x6) для изотропного материала в 3D"""
    # Исправлены математические операторы
    factor = E / ((1.0 + nu) * (1.0 - 2.0 * nu))

    D = np.zeros((6, 6))
    D[0, 0] = D[1, 1] = D[2, 2] = 1.0 - nu
    D[0, 1] = D[1, 0] = D[0, 2] = D[2, 0] = D[1, 2] = D[2, 1] = nu
    D[3, 3] = D[4, 4] = D[5, 5] = (1.0 - 2.0 * nu) / 2.0

    return factor * D


def calculate_tet_volume_and_B(nodes):
    """Вычисление объема тетраэдра и матрицы [B] (6x12)"""
    # Матрица координат узлов для вычисления определителя (Якобиана)
    ones = np.ones((4, 1))
    C = np.hstack((ones, nodes))

    volume = np.linalg.det(C) / 6.0
    abs_volume = abs(volume)

    ic = np.linalg.inv(C)

    # Производные функций формы по x, y, z
    dN_dx = ic[1, :]
    dN_dy = ic[2, :]
    dN_dz = ic[3, :]

    B = np.zeros((6, 12))
    for i in range(4):
        B[0, i * 3] = dN_dx[i]
        B[1, i * 3 + 1] = dN_dy[i]
        B[2, i * 3 + 2] = dN_dz[i]

        B[3, i * 3] = dN_dy[i]
        B[3, i * 3 + 1] = dN_dx[i]

        B[4, i * 3 + 1] = dN_dz[i]
        B[4, i * 3 + 2] = dN_dy[i]

        B[5, i * 3] = dN_dz[i]
        B[5, i * 3 + 2] = dN_dx[i]

    return abs_volume, B


def export_3layer_abaqus_inp(filename, points, tets_outer, tets_core, tets_inner):
    """
    Прямая запись файла Abaqus (.inp) с 3 слоями и АВТОМАТИЧЕСКИМИ группами
    узлов Bottom_Nodes (Y=0) и Top_Nodes (Y=max) для ANSYS.
    """
    with open(filename, 'w', encoding='utf-8') as f:
        f.write("*HEADING\n")
        f.write("Three-layer sandwich panel mesh exported from Python\n")

        # 1. Записываем все узлы
        f.write("*NODE\n")
        for i, pt in enumerate(points, start=1):
            f.write(f"{i}, {pt[0]:.8e}, {pt[1]:.8e}, {pt[2]:.8e}\n")

        elem_id = 1

        # 2. Слой 1: Наружная обшивка (Outer_Skin)
        f.write("*ELEMENT, TYPE=C3D4, ELSET=Outer_Skin\n")
        for tet in tets_outer:
            n1, n2, n3, n4 = tet[0] + 1, tet[1] + 1, tet[2] + 1, tet[3] + 1
            f.write(f"{elem_id}, {n1}, {n2}, {n3}, {n4}\n")
            elem_id += 1

        # 3. Слой 2: Утеплитель (Core_Layer)
        f.write("*ELEMENT, TYPE=C3D4, ELSET=Core_Layer\n")
        for tet in tets_core:
            n1, n2, n3, n4 = tet[0] + 1, tet[1] + 1, tet[2] + 1, tet[3] + 1
            f.write(f"{elem_id}, {n1}, {n2}, {n3}, {n4}\n")
            elem_id += 1

        # 4. Слой 3: Внутренняя обшивка (Inner_Skin)
        f.write("*ELEMENT, TYPE=C3D4, ELSET=Inner_Skin\n")
        for tet in tets_inner:
            n1, n2, n3, n4 = tet[0] + 1, tet[1] + 1, tet[2] + 1, tet[3] + 1
            f.write(f"{elem_id}, {n1}, {n2}, {n3}, {n4}\n")
            elem_id += 1

        # 5. Секции и материалы для 3 слоев
        f.write("*SOLID SECTION, ELSET=Outer_Skin, MATERIAL=Mat_Outer_Steel\n")
        f.write("*SOLID SECTION, ELSET=Core_Layer, MATERIAL=Mat_Core_Foam\n")
        f.write("*SOLID SECTION, ELSET=Inner_Skin, MATERIAL=Mat_Inner_Steel\n")

        f.write("*MATERIAL, NAME=Mat_Outer_Steel\n*ELASTIC\n2.0e11, 0.3\n")
        f.write("*MATERIAL, NAME=Mat_Core_Foam\n*ELASTIC\n5.0e7, 0.4\n")
        f.write("*MATERIAL, NAME=Mat_Inner_Steel\n*ELASTIC\n2.0e11, 0.3\n")

        # 6. АВТОМАТИЧЕСКИЕ ГРУППЫ УЗЛОВ НИЗА И ВЕРХА ДЛЯ ANSYS (БЕЗ ОКОН!)
        y_min = np.min(points[:, 1])
        y_max = np.max(points[:, 1])

        bottom_nodes = [i + 1 for i, pt in enumerate(points) if abs(pt[1] - y_min) < 1e-4]
        top_nodes = [i + 1 for i, pt in enumerate(points) if abs(pt[1] - y_max) < 1e-4]

        f.write("*NSET, NSET=Bottom_Nodes\n")
        for i in range(0, len(bottom_nodes), 10):
            f.write(", ".join(map(str, bottom_nodes[i:i + 10])) + "\n")

        f.write("*NSET, NSET=Top_Nodes\n")
        for i in range(0, len(top_nodes), 10):
            f.write(", ".join(map(str, top_nodes[i:i + 10])) + "\n")


def assemble_global_stiffness():
    print("\n[1/4] Чтение сетки из файла...")
    mesh = meshio.read(config.MESH_FILE)
    points = mesh.points
    num_nodes = len(points)
    total_dofs = num_nodes * 3
    print(f"  Узлов: {num_nodes}, Степеней свободы: {total_dofs}")

    row_indices, col_indices, values = [], [], []

    D_outer = get_elasticity_matrix(config.MATERIALS["outer_skin"]["E"], config.MATERIALS["outer_skin"]["nu"])
    D_core = get_elasticity_matrix(config.MATERIALS["core"]["E"], config.MATERIALS["core"]["nu"])
    D_inner = get_elasticity_matrix(config.MATERIALS["inner_skin"]["E"], config.MATERIALS["inner_skin"]["nu"])

    print("\n================ РАСЧЕТЫ ДЛЯ ПОЯСНИТЕЛЬНОЙ ЗАПИСКИ ================")
    print_formatted_matrix("Матрица упругости [D] (Обшивка - Сталь)", D_outer)
    print_formatted_matrix("Матрица упругости [D] (Утеплитель)", D_core)

    tets_list = []
    for cell_block in mesh.cells:
        if cell_block.type == "tetra":
            tets_list.append(cell_block.data)

    if not tets_list:
        raise ValueError("В сетке не найдены тетраэдры!")

    tets = np.vstack(tets_list)

    # =======================================================================
    # === ЭКСПОРТ СЕТКИ В ANSYS С ГАРАНТИРОВАННЫМ РАЗДЕЛЕНИЕМ НА 3 СЛОЯ ===
    # =======================================================================
    print("\n[+] Подготовка и экспорт 3-слойной сетки для ANSYS Workbench...")
    tets_outer, tets_core, tets_inner = [], [], []

    # Жестко берем геометрические границы слоев из генератора сетки (0.05 и 0.25 м)
    z_bound_1 = 0.05
    z_bound_2 = 0.25

    for tet in tets:
        tet_nodes = points[tet]
        z_center = np.mean(tet_nodes[:, 2])

        if z_center <= z_bound_1:
            tets_outer.append(tet)
        elif z_center <= z_bound_2:
            tets_core.append(tet)
        else:
            tets_inner.append(tet)

    inp_filename = "panel_3layers.inp"
    export_3layer_abaqus_inp(inp_filename, points, tets_outer, tets_core, tets_inner)
    print(f"  -> Успешно сохранено в '{inp_filename}'")
    print(
        f"  -> Элементов по слоям: Внешний={len(tets_outer)}, Утеплитель={len(tets_core)}, Внутренний={len(tets_inner)}")
    # =======================================================================

    print(f"\n[3/4] Вычисление локальных матриц и ансамблирование ({len(tets)} элементов)...")

    for count, tet in enumerate(tets):
        tet_nodes = points[tet]

        z_center = np.mean(tet_nodes[:, 2])
        if z_center <= config.T_OUTER:
            D = D_outer
        elif z_center <= (config.T_OUTER + config.T_CORE):
            D = D_core
        else:
            D = D_inner

        vol, B = calculate_tet_volume_and_B(tet_nodes)
        K_e = B.T @ D @ B * vol

        if count == 0:
            print(f"\n--- Детальный расчет для Элемента №0 (Узлы: {tet}) ---")
            print(f"  Объем тетраэдра V = {vol:.6E} м^3")
            print_formatted_matrix("Градиентная матрица деформаций [B]", B)
            print_formatted_matrix("Локальная матрица жесткости [K_e]", K_e)
            print("===================================================================\n")

        dofs = np.zeros(12, dtype=int)
        for i in range(4):
            dofs[i * 3] = tet[i] * 3
            dofs[i * 3 + 1] = tet[i] * 3 + 1
            dofs[i * 3 + 2] = tet[i] * 3 + 2

        for i in range(12):
            for j in range(12):
                row_indices.append(dofs[i])
                col_indices.append(dofs[j])
                values.append(K_e[i, j])

        if count % 5000 == 0 and count > 0:
            print(f"  Обработано {count} элементов...")

    print("[4/4] Создание глобальной разреженной матрицы...")
    K_global = sp.coo_matrix((values, (row_indices, col_indices)), shape=(total_dofs, total_dofs)).tocsr()

    return K_global, points, tets


def apply_bcs_and_solve(K_global, points):
    print("\n[1/3] Поиск граничных узлов и приложения нагрузки...")
    num_nodes = len(points)
    total_dofs = num_nodes * 3

    fixed_dofs = []
    loaded_nodes = []

    TOL = 1e-4
    for i, (x, y, z) in enumerate(points):
        # Жесткая заделка снизу (грань Y = 0)
        if abs(y) < TOL:
            fixed_dofs.extend([i * 3, i * 3 + 1, i * 3 + 2])

        # Поиск узлов на верхней грани (Y = B)
        if abs(y - config.B) < TOL:
            loaded_nodes.append(i)

    print(f"  Зафиксировано степеней свободы: {len(fixed_dofs)}")
    print(f"  Узлов под нагрузкой: {len(loaded_nodes)}")

    F_full = np.zeros(total_dofs)
    total_force_y = -50000.0  # -50 кН вниз

    if len(loaded_nodes) > 0:
        force_per_node = total_force_y / len(loaded_nodes)
        for node in loaded_nodes:
            F_full[node * 3 + 1] = force_per_node  # +1 соответствует оси Y

    print("[2/3] Урезание матриц с учетом граничных условий (слайсинг)...")
    all_dofs = np.arange(total_dofs)
    free_dofs = np.setdiff1d(all_dofs, fixed_dofs)

    K_reduced = K_global[free_dofs, :][:, free_dofs]
    F_reduced = F_full[free_dofs]

    print("[3/3] Решение СЛАУ...")
    U_reduced = spla.spsolve(K_reduced, F_reduced)

    U_full = np.zeros(total_dofs)
    U_full[free_dofs] = U_reduced

    max_disp = np.max(np.abs(U_full)) * 1000  # перевод в мм
    print("  Решение успешно найдено!")
    print(f"  Максимальное перемещение: {max_disp:.3f} мм")

    return U_full


if __name__ == "__main__":
    K_global, points, tets = assemble_global_stiffness()
    print("\nМатрица жесткости собрана. Размер:", K_global.shape)

    U_full = apply_bcs_and_solve(K_global, points)