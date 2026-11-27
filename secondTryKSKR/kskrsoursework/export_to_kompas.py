import os
from win32com.client import CastTo, gencache


def get_kompas_app():
    """Подключение к КОМПАС-3D v20 через API7."""
    app = gencache.EnsureDispatch("Kompas.Application.7")
    app.Visible = True
    app.HideMessage = 1  # ksHideMessageYes — не блокировать сохранение диалогами
    return app


def close_if_open(app, filepath):
    """Закрывает документ в КОМПАС, если файл с таким путем уже открыт."""
    target = os.path.normcase(os.path.abspath(filepath))
    docs = app.Documents
    for i in range(docs.Count - 1, -1, -1):
        d = docs.Item(i)
        if d.PathName and os.path.normcase(os.path.abspath(d.PathName)) == target:
            d.Close(1)  # 1 = kdDoNotSaveChanges


def add_rect(draw_cont, x, y, w, h, style=1):
    """Рисует прямоугольник (style=1 — основная линия)."""
    rect = draw_cont.Rectangles.Add()
    rect.X = x
    rect.Y = y
    rect.Width = w
    rect.Height = h
    rect.Angle = 0.0
    rect.Style = style
    rect.Update()
    return rect


def add_lin_dim(sym_cont, x1, y1, x2, y2, x3, y3, orientation):
    """
    Проставляет линейный размер по ГОСТ (API7).
    orientation: 1 — горизонтальный (ksLinDHorizontal),
                 2 — вертикальный (ksLinDVertical).
    """
    dim = sym_cont.LineDimensions.Add()
    dim.X1, dim.Y1 = float(x1), float(y1)
    dim.X2, dim.Y2 = float(x2), float(y2)
    dim.X3, dim.Y3 = float(x3), float(y3)
    dim.Orientation = int(orientation)
    dim.Update()
    return dim


def add_hatch_on_rect(draw_cont, rect, angle=45.0, step=3.0, style=0):
    """
    Накладывает штриховку внутрь прямоугольного контура.
    style: 0 — металл (наклонные линии), 1 — неметалл (сетка).
    """
    hatch = draw_cont.Hatches.Add()
    hatch_param = CastTo(hatch, "IHatchParam")
    hatch_param.HatchAngle = float(angle)
    hatch_param.Step = float(step)
    hatch_param.Style = int(style)

    boundaries = CastTo(hatch, "IBoundariesObject")
    boundaries.AddBoundaries(rect, False)
    hatch.Update()
    return hatch


def set_cell_text(table, row, col, value, align=1, height=5.0, bold=False):
    """Записывает текст в ячейку таблицы (align: 0-лево, 1-центр, 2-право)."""
    cell = table.Cell(row, col)
    text = CastTo(cell.Text, "IText")
    text.Str = str(value)

    try:
        line = text.TextLine(0)
        line.Align = align
        item = line.TextItem(0)
        font = CastTo(item.Font, "ITextFont")
        font.Height = height
        font.Bold = bold
        item.Update()
    except Exception:
        pass


def build_comparison_table(sym_container, comparison_rows, summary_rows):
    """Строит таблицу сравнения и возвращает ее (объект, ширина, высота)."""
    headers = ["№", "ANSYS (Па)", "Python (Па)", "Разница (Па)", "Погрешность (%)"]
    col_widths = [45.0, 85.0, 85.0, 75.0, 75.0]  # Суммарно 365 мм
    row_height = 12.0
    header_height = 16.0

    n_data = len(comparison_rows)
    n_summary = len(summary_rows)
    n_rows = 1 + n_data + 1 + n_summary
    n_cols = len(headers)

    drawing_table = sym_container.DrawingTables.Add(n_rows, n_cols, row_height, 73.0, 0)
    table = CastTo(drawing_table, "ITable")

    for col_idx, width in enumerate(col_widths):
        try:
            fmt = CastTo(table.Cell(0, col_idx), "ICellFormat")
            fmt.Width = width
            fmt.Height = header_height
        except Exception:
            pass

    for col_idx, title in enumerate(headers):
        set_cell_text(table, 0, col_idx, title, align=1, height=5.0, bold=True)

    for i, row_data in enumerate(comparison_rows):
        r = 1 + i
        for col_idx, val in enumerate(row_data):
            set_cell_text(table, r, col_idx, val, align=1, height=4.5, bold=False)

    summary_title_row = 1 + n_data
    table.Range(summary_title_row, 0, summary_title_row, n_cols - 1).CombineCells()
    set_cell_text(
        table,
        summary_title_row,
        0,
        "Сводка по 15 максимальным элементам",
        align=1,
        height=5.0,
        bold=False,
    )

    for j, (label, val) in enumerate(summary_rows):
        r = summary_title_row + 1 + j
        table.Range(r, 0, r, 2).CombineCells()
        table.Range(r, 3, r, 4).CombineCells()
        set_cell_text(table, r, 0, label, align=0, height=4.5, bold=False)
        set_cell_text(table, r, 3, val, align=1, height=4.5, bold=False)

    drawing_table.Update()

    # Вычисляем фактические габариты таблицы для точного центрирования
    try:
        total_w = sum(CastTo(table.Cell(0, c), "ICellFormat").Width for c in range(n_cols))
        total_h = sum(CastTo(table.Cell(r, 0), "ICellFormat").Height for r in range(n_rows))
    except Exception:
        total_w = sum(col_widths)
        total_h = header_height + (n_rows - 1) * row_height

    return drawing_table, total_w, total_h


def create_detail_drawing(app, save_path):
    """Создает отдельный файл с чертежом детали на горизонтальном листе А2."""
    save_path = os.path.abspath(save_path)
    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    close_if_open(app, save_path)

    doc = app.Documents.Add(1)  # 1 = ksDocumentDrawing
    doc.Active = True
    doc2d = CastTo(doc, "IKompasDocument2D")

    # Горизонтальный лист А2 (594 x 420 мм)
    sheet = doc.LayoutSheets.Item(0)
    sheet.Format.Format = 2
    sheet.Format.VerticalOrientation = False
    sheet.LayoutStyleNumber = 1
    sheet.Update()

    views = doc2d.ViewsAndLayersManager.Views
    view = views.Add(1)  # 1 = vt_Normal
    view.Name = "Сэндвич-панель"
    view.X = 50.0
    view.Y = 140.0
    view.Scale = 1.0 / 15.0
    view.Current = True
    view.Update()

    draw = CastTo(view, "IDrawingContainer")
    sym = CastTo(view, "ISymbols2DContainer")

    # Лицевая сторона (6000 x 3000 мм)
    add_rect(draw, 0, 0, 6000, 3000)        # Внешний контур панели
    add_rect(draw, 400, 1000, 1200, 1200)   # Левое окно
    add_rect(draw, 2400, 0, 1200, 2200)     # Центральный проем
    add_rect(draw, 4400, 1000, 1200, 1200)  # Правое окно

    # Размеры лицевой стороны (1 — горизонтальный, 2 — вертикальный)
    add_lin_dim(sym, 0, 0, 6000, 0, 3000, -750, 1)          # 6000 снизу
    add_lin_dim(sym, 0, 0, 2400, 0, 1200, -380, 1)          # 2400 до проема
    add_lin_dim(sym, 6000, 0, 6000, 3000, 6400, 1500, 2)    # 3000 справа
    add_lin_dim(sym, 400, 0, 400, 1000, 200, 500, 2)        # 1000 под левым окном
    add_lin_dim(sym, 400, 1000, 400, 2200, 200, 1600, 2)    # 1200 высота левого окна
    add_lin_dim(sym, 400, 1000, 1600, 1000, 1000, 720, 1)   # 1200 ширина левого окна
    add_lin_dim(sym, 2400, 0, 2400, 2200, 2150, 1100, 2)    # 2200 высота проема
    add_lin_dim(sym, 2400, 2200, 3600, 2200, 3000, 2500, 1) # 1200 ширина проема
    add_lin_dim(sym, 4400, 2200, 6000, 2200, 5200, 2500, 1) # 1600 от левого угла правого окна до края

    # Вид сбоку (разрез слоев 50 / 200 / 50)
    sx = 6850.0
    r_outer = add_rect(draw, sx, 0, 50, 3000)         # Наружная сталь 50
    r_core = add_rect(draw, sx + 50, 0, 200, 3000)    # Утеплитель 200
    r_inner = add_rect(draw, sx + 250, 0, 50, 3000)   # Внутренняя сталь 50

    # Штриховка слоев: style=0 (металл), style=1 (сетка/неметалл)
    add_hatch_on_rect(draw, r_outer, angle=45.0, step=2.0, style=0)
    add_hatch_on_rect(draw, r_core, angle=45.0, step=4.0, style=1)
    add_hatch_on_rect(draw, r_inner, angle=45.0, step=2.0, style=0)

    # Размеры слоев сверху вида сбоку (50 по краям, 200 чуть выше)
    add_lin_dim(sym, sx, 3000, sx + 50, 3000, sx - 250, 3250, 1)
    add_lin_dim(sym, sx + 250, 3000, sx + 300, 3000, sx + 550, 3250, 1)
    add_lin_dim(sym, sx + 50, 3000, sx + 250, 3000, sx + 150, 3600, 1)

    view.Update()
    saved = doc.SaveAs(save_path)
    print(f"[Деталь]  SaveAs={saved} | Файл на диске={os.path.exists(save_path)} -> {save_path}")


def create_table_drawing(app, comparison_rows, summary_rows, save_path):
    """Создает отдельный файл с таблицей сравнения по центру вертикального листа А2."""
    save_path = os.path.abspath(save_path)
    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    close_if_open(app, save_path)

    doc = app.Documents.Add(1)  # 1 = ksDocumentDrawing
    doc.Active = True
    doc2d = CastTo(doc, "IKompasDocument2D")

    # Вертикальный лист А2 (420 x 594 мм)
    sheet = doc.LayoutSheets.Item(0)
    sheet.Format.Format = 2
    sheet.Format.VerticalOrientation = True
    sheet.LayoutStyleNumber = 1
    sheet.Update()

    views = doc2d.ViewsAndLayersManager.Views
    view = views.Add(1)
    view.Name = "Таблица сравнения"
    view.X = 0.0
    view.Y = 0.0
    view.Scale = 1.0
    view.Current = True
    view.Update()

    sym = CastTo(view, "ISymbols2DContainer")
    _, total_w, total_h = build_comparison_table(sym, comparison_rows, summary_rows)

    # Центр рабочей области А2 (рамка: X от 20 до 415, Y над штампом от 60 до 589)
    center_x = (20.0 + 415.0) / 2.0   # 217.5 мм
    center_y = (60.0 + 589.0) / 2.0   # 324.5 мм

    # Таблица строится вправо (+X) и вниз (-Y) от начала координат вида
    view.X = center_x - total_w / 2.0
    view.Y = center_y + total_h / 2.0
    view.Update()

    saved = doc.SaveAs(save_path)
    print(f"[Таблица] SaveAs={saved} | Файл на диске={os.path.exists(save_path)} -> {save_path}")


if __name__ == "__main__":
    comparison_data = [
        ("38013",  "658000,00", "646454,62", "11545,38", "1,75"),
        ("37224",  "654000,00", "642320,20", "11679,80", "1,79"),
        ("179521", "630000,00", "619699,20", "10300,73", "1,64"),
        ("179764", "626000,00", "615457,95", "10542,05", "1,68"),
        ("38020",  "624000,00", "613305,08", "10694,92", "1,71"),
        ("177926", "622000,00", "612087,85", "9912,15",  "1,59"),
        ("38017",  "619000,00", "608283,36", "10716,64", "1,73"),
        ("37020",  "613000,00", "602228,22", "10771,78", "1,76"),
        ("179663", "607000,00", "597411,71", "9588,29",  "1,58"),
        ("3468",   "600000,00", "598120,33", "1879,67",  "0,31"),
        ("22178",  "593000,00", "586744,16", "6255,84",  "1,05"),
        ("180688", "585000,00", "580183,96", "4816,07",  "0,82"),
        ("179439", "584000,00", "574628,02", "9371,98",  "1,60"),
        ("10190",  "571000,00", "568737,57", "2262,43",  "0,40"),
        ("33132",  "558000,00", "545281,79", "12718,21", "2,28"),
    ]

    summary_data = [
        ("Среднее напряжение ANSYS",         "609600,00 Па"),
        ("Среднее напряжение Python",        "600729,60 Па"),
        ("Погрешность по среднему",          "1,4551 %"),
        ("Средняя поэлементная погрешность", "1,4471 %"),
    ]

    kompas_app = get_kompas_app()
    create_detail_drawing(
        kompas_app,
        save_path=r"D:\TempMatrix\Sandwich_Detail_A2.cdw",
    )
    create_table_drawing(
        kompas_app,
        comparison_data,
        summary_data,
        save_path=r"D:\TempMatrix\Comparison_Table_A2.cdw",
    )