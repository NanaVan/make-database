#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import sys
import time
import sqlite3
import platform
import pandas as pd

from PyQt5.QtCore import Qt, QThread, pyqtSignal
from PyQt5.QtGui import QFont
from PyQt5.QtSql import QSqlDatabase, QSqlTableModel, QSqlQuery
from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGridLayout, QGroupBox, QLabel, QComboBox, QCheckBox, QLineEdit,
    QPushButton, QFileDialog, QTableView, QHeaderView, QAbstractItemView,
    QMessageBox, QStatusBar, QSplitter
)

# ==============================================================================
# 1. 常量与物理/格式配置
# ==============================================================================
ME_U = 5.485799090441e-4       # CODATA 2022 电子质量 (u)
KEV2U = 1.07354410083e-6       # 1 keV 对应的原子质量单位 (u)
CF_PAGES_LIMIT_MIB = 25.0      # Cloudflare Pages 单文件上限 (MiB)

NUBASE_DIR = "./nubase-files"
BINDING_ENERGY_CSV = "./binding_energy.csv"

NUBASE_FILES = {
    "NUBASE1997": ("1997", "nubtab97.asc"),
    "NUBASE2003": ("2003", "nubtab03.txt"),
    "NUBASE2012": ("2012", "nubtab12.asc"),
    "NUBASE2016": ("2016", "nubtab16d.asc"),
    "NUBASE2020": ("2020", "nubase_4.mas20.txt"),
    "NUBASE2026": ("2026", "nubase.mas26.txt"),
}

# Z -> Element 符号映射表 (Z = 0..118)
Z_TO_ELEMENT = {
    0: "n", 1: "H", 2: "He", 3: "Li", 4: "Be", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F",
    10: "Ne", 11: "Na", 12: "Mg", 13: "Al", 14: "Si", 15: "P", 16: "S", 17: "Cl", 18: "Ar",
    19: "K", 20: "Ca", 21: "Sc", 22: "Ti", 23: "V", 24: "Cr", 25: "Mn", 26: "Fe", 27: "Co",
    28: "Ni", 29: "Cu", 30: "Zn", 31: "Ga", 32: "Ge", 33: "As", 34: "Se", 35: "Br", 36: "Kr",
    37: "Rb", 38: "Sr", 39: "Y", 40: "Zr", 41: "Nb", 42: "Mo", 43: "Tc", 44: "Ru", 45: "Rh",
    46: "Pd", 47: "Ag", 48: "Cd", 49: "In", 50: "Sn", 51: "Sb", 52: "Te", 53: "I", 54: "Xe",
    55: "Cs", 56: "Ba", 57: "La", 58: "Ce", 59: "Pr", 60: "Nd", 61: "Pm", 62: "Sm", 63: "Eu",
    64: "Gd", 65: "Tb", 66: "Dy", 67: "Ho", 68: "Er", 69: "Tm", 70: "Yb", 71: "Lu", 72: "Hf",
    73: "Ta", 74: "W", 75: "Re", 76: "Os", 77: "Ir", 78: "Pt", 79: "Au", 80: "Hg", 81: "Tl",
    82: "Pb", 83: "Bi", 84: "Po", 85: "At", 86: "Rn", 87: "Fr", 88: "Ra", 89: "Ac", 90: "Th",
    91: "Pa", 92: "U", 93: "Np", 94: "Pu", 95: "Am", 96: "Cm", 97: "Bk", 98: "Cf", 99: "Es",
    100: "Fm", 101: "Md", 102: "No", 103: "Lr", 104: "Rf", 105: "Db", 106: "Sg", 107: "Bh",
    108: "Hs", 109: "Mt", 110: "Ds", 111: "Rg", 112: "Cn", 113: "Nh", 114: "Fl", 115: "Mc",
    116: "Lv", 117: "Ts", 118: "Og",
}

# 全部 14 列定义（顺序与 SQLite 类型）
ALL_COLUMNS = [
    ("A", "INT NOT NULL"),
    ("ELEMENT", "CHAR(2) NOT NULL"),
    ("Q", "INT NOT NULL"),
    ("Z", "INT NOT NULL"),
    ("N", "INT NOT NULL"),
    ("ISOMERIC", "CHAR(1) NOT NULL"),
    ("TYPE", "TEXT NOT NULL"),
    ("MASS", "DOUBLE"),
    ("MASSACC", "REAL"),
    ("BINDING_ENERGY", "DOUBLE"),
    ("SOURCE", "TEXT"),
    ("JPI", "TEXT"),
    ("HALFLIFE", "TEXT"),
    ("DECAYMODE", "TEXT"),
]

COL_TYPE_MAP = dict(ALL_COLUMNS)
ALL_COL_NAMES = [c[0] for c in ALL_COLUMNS]

COLUMN_PRESETS = {
    "全部列 (Full, 14列)": list(ALL_COL_NAMES),
    "onlineTool (9列)": ["A", "ELEMENT", "Q", "Z", "N", "ISOMERIC", "TYPE", "MASS", "HALFLIFE"],
}

# 快捷查询正则: 208Pb79(0)+ / 208Pb79 / 208Pb / Pb79(1) / Pb / 1n0(0)
ION_QUERY_RE = re.compile(
    r"^\s*(?P<A>\d+)?\s*(?P<EL>[A-Za-z]{1,2})\s*(?P<Q>\d+)?(?:\s*\(\s*(?P<ISO>[0-9A-Za-z])\s*\))?\s*\+?\s*$"
)


def get_format_spec(year: str) -> dict:
    """不同年份 NUBASE 固定列宽切片规则"""
    if year in ("1997", "2003"):
        return {"mass": (18, 29), "d_mass": (29, 38), "hl": (60, 71), "jpi": (79, 93), "decay": (106, 209)}
    elif year in ("2012", "2016"):
        return {"mass": (18, 29), "d_mass": (29, 38), "hl": (60, 71), "jpi": (79, 93), "decay": (110, 209)}
    else:  # 2020, 2026
        return {"mass": (18, 31), "d_mass": (31, 42), "hl": (69, 80), "jpi": (88, 102), "decay": (119, 209)}


def load_binding_energy_dict(csv_path: str) -> dict:
    """将 binding_energy.csv 预加载为 O(1) 字典 {(element, Q): energy_ev}"""
    df = pd.read_csv(csv_path, comment="#")
    be_dict = {}
    for el, q, val in zip(df["Element"], df["Q"], df["Binding Energy"]):
        be_dict[(str(el).strip(), int(q))] = float(val)
    return be_dict


def build_nubase_db(
    nubase_path: str,
    binding_csv: str,
    year: str,
    columns: list,
    output_path: str,
    create_indexes: bool = True,
) -> dict:
    """核心建库引擎：解析 NUBASE 文本并批量写入 SQLite"""
    t0 = time.perf_counter()

    if not os.path.exists(nubase_path):
        raise FileNotFoundError(f"找不到 NUBASE 文件: {nubase_path}")
    if not os.path.exists(binding_csv):
        raise FileNotFoundError(f"找不到结合能文件: {binding_csv}")
    if not columns:
        raise ValueError("请至少选择一列进行导出。")

    out_dir = os.path.dirname(os.path.abspath(output_path))
    if out_dir and not os.path.exists(out_dir):
        os.makedirs(out_dir, exist_ok=True)

    if os.path.exists(output_path):
        os.remove(output_path)

    be_dict = load_binding_energy_dict(binding_csv)
    spec = get_format_spec(year)

    col_defs = ", ".join(f"{col} {COL_TYPE_MAP[col]}" for col in columns)
    placeholders = ", ".join(["?"] * len(columns))
    insert_sql = f"INSERT INTO IONICDATA ({', '.join(columns)}) VALUES ({placeholders})"

    rows_buffer = []
    skipped = {"non_exist": 0, "mix": 0, "no_mass": 0, "no_be": 0}

    with open(nubase_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            if len(line) < 25:
                continue

            lower_line = line.lower()
            if "non-exist" in lower_line:
                skipped["non_exist"] += 1
                continue
            if "mix" in lower_line:
                skipped["mix"] += 1
                continue

            try:
                A = int(line[0:3])
                Z = int(line[4:7])
            except ValueError:
                continue

            isomer_state = line[7]
            element = Z_TO_ELEMENT.get(Z)
            if element is None:
                continue

            mass_tokens = line[spec["mass"][0]:spec["mass"][1]].split()
            if not mass_tokens:
                skipped["no_mass"] += 1
                continue

            dm_tokens = line[spec["d_mass"][0]:spec["d_mass"][1]].split()
            m_str = mass_tokens[0]
            dm_str = dm_tokens[0] if dm_tokens else "0"

            try:
                if m_str.endswith("#"):
                    atomic_mass = A + float(m_str[:-1]) * KEV2U
                    source = "estimated"
                else:
                    atomic_mass = A + float(m_str) * KEV2U
                    source = "measured"
                mass_acc = float(dm_str.rstrip("#")) * KEV2U
            except ValueError:
                skipped["no_mass"] += 1
                continue

            hl_stubs = line[spec["hl"][0]:spec["hl"][1]].split()
            if hl_stubs:
                hl = hl_stubs[0].rstrip("#")
                if hl and hl[-1].isdigit() and len(hl_stubs) > 1:
                    hl += " " + hl_stubs[1]
            else:
                hl = "n/a"

            jpi_raw = ",".join(line[spec["jpi"][0]:spec["jpi"][1]].split())
            decay_raw = line[spec["decay"][0]:spec["decay"][1]].strip()

            Q = Z
            had_any_charge_state = False

            while True:
                if Z == 0 and Q == 0:
                    ion_mass = atomic_mass
                    be_ev = 0.0
                    jpi = jpi_raw
                    decay_mode = decay_raw
                elif Z == Q and (element, 0) in be_dict:
                    be0 = be_dict[(element, 0)]
                    ion_mass = atomic_mass - Q * ME_U + (be0 / 1e3) * KEV2U
                    be_ev = be0
                    jpi = jpi_raw
                    decay_mode = decay_raw
                elif Q > 0 and (element, 0) in be_dict and (element, Q) in be_dict:
                    be_diff = be_dict[(element, 0)] - be_dict[(element, Q)]
                    ion_mass = atomic_mass - Q * ME_U + (be_diff / 1e3) * KEV2U
                    be_ev = be_diff
                    jpi = ""
                    decay_mode = ""
                else:
                    if not had_any_charge_state:
                        skipped["no_be"] += 1
                    break

                had_any_charge_state = True
                e_count = Z - Q
                ion_type = "bare" if e_count == 0 else f"{Z_TO_ELEMENT[e_count]}-like"

                record_map = {
                    "A": A,
                    "ELEMENT": element,
                    "Q": Q,
                    "Z": Z,
                    "N": A - Z,
                    "ISOMERIC": isomer_state,
                    "TYPE": ion_type,
                    "MASS": ion_mass,
                    "MASSACC": mass_acc,
                    "BINDING_ENERGY": be_ev,
                    "SOURCE": source,
                    "JPI": jpi,
                    "HALFLIFE": hl,
                    "DECAYMODE": decay_mode,
                }
                rows_buffer.append(tuple(record_map[c] for c in columns))

                if Q == 0:
                    break
                Q -= 1

    conn = sqlite3.connect(output_path)
    try:
        cur = conn.cursor()
        cur.execute("PRAGMA synchronous = OFF;")
        cur.execute("PRAGMA journal_mode = MEMORY;")
        cur.execute(f"CREATE TABLE IONICDATA ({col_defs});")
        cur.executemany(insert_sql, rows_buffer)

        # 仅在本地模式下建立查询索引；网页端模式跳过索引以保持体积 < 25 MiB
        if create_indexes:
            col_set = set(columns)
            if "A" in col_set:
                cur.execute("CREATE INDEX idx_a ON IONICDATA (A);")
            if "ELEMENT" in col_set:
                cur.execute("CREATE INDEX idx_el ON IONICDATA (ELEMENT COLLATE NOCASE);")
            if "Q" in col_set:
                cur.execute("CREATE INDEX idx_q ON IONICDATA (Q);")
            if {"A", "ELEMENT", "Q"}.issubset(col_set):
                cur.execute("CREATE INDEX idx_a_el_q ON IONICDATA (A, ELEMENT COLLATE NOCASE, Q);")

        conn.commit()
    finally:
        conn.close()

    elapsed = time.perf_counter() - t0
    size_mib = os.path.getsize(output_path) / (1024 * 1024)
    return {
        "output_path": output_path,
        "rows": len(rows_buffer),
        "cols": len(columns),
        "elapsed": elapsed,
        "size_mib": size_mib,
        "create_indexes": create_indexes,
        "skipped": skipped,
    }


# ==============================================================================
# 2. 后台建库线程
# ==============================================================================
class BuildWorker(QThread):
    finished_sig = pyqtSignal(dict)
    error_sig = pyqtSignal(str)

    def __init__(self, nubase_path, binding_csv, year, columns, output_path, create_indexes):
        super().__init__()
        self.nubase_path = nubase_path
        self.binding_csv = binding_csv
        self.year = year
        self.columns = columns
        self.output_path = output_path
        self.create_indexes = create_indexes

    def run(self):
        try:
            info = build_nubase_db(
                nubase_path=self.nubase_path,
                binding_csv=self.binding_csv,
                year=self.year,
                columns=self.columns,
                output_path=self.output_path,
                create_indexes=self.create_indexes,
            )
            self.finished_sig.emit(info)
        except Exception as e:
            self.error_sig.emit(str(e))


# ==============================================================================
# 3. 主 GUI 窗口
# ==============================================================================
class NubaseDbGui(QMainWindow):
    DB_CONN_NAME = "nubase_viewer_conn"

    def __init__(self):
        super().__init__()
        self.db = None
        self.model = None
        self.current_db_path = None
        self.current_db_columns = set()
        self.worker = None
        self._syncing_preset = False

        self.apply_global_font()
        self.init_ui()

    def apply_global_font(self):
        curr_system = platform.system()
        if curr_system == "Windows":
            font_family = ["Microsoft YaHei UI", "Consolas", "Courier New"]
        elif curr_system == "Darwin":
            font_family = ["PingFang SC", "Menlo", "Heiti SC"]
        else:
            font_family = ["Noto Sans CJK SC", "WenQuanYi Zen Hei", "DejaVu Sans"]

        font = QFont()
        font.setFamilies(font_family)
        font.setPointSize(10)
        QApplication.instance().setFont(font)

    def init_ui(self):
        self.setWindowTitle("NUBASE 离子数据库生成与浏览器")
        self.resize(1280, 820)

        central = QWidget()
        self.setCentralWidget(central)
        root_layout = QVBoxLayout(central)

        splitter = QSplitter(Qt.Vertical)
        root_layout.addWidget(splitter)

        # ==================== 上半部分：功能区 ====================
        top_widget = QWidget()
        top_layout = QVBoxLayout(top_widget)
        top_layout.setContentsMargins(4, 4, 4, 4)

        # --- 1) 数据库生成配置 ---
        gen_group = QGroupBox("1. 数据库生成配置")
        gen_layout = QVBoxLayout(gen_group)

        # 第一行：年份选择 + 网页端模式勾选项 + 输出目录/文件名
        row1 = QHBoxLayout()
        row1.addWidget(QLabel("NUBASE 版本:"))
        self.combo_version = QComboBox()
        self.combo_version.addItems(list(NUBASE_FILES.keys()))
        self.combo_version.setCurrentText("NUBASE2026")
        row1.addWidget(self.combo_version)

        row1.addSpacing(12)
        self.cb_web_mode = QCheckBox("网页端模式 (Cloudflare Pages: 不建索引，体积 < 25 MiB)")
        self.cb_web_mode.setChecked(False)
        self.cb_web_mode.setToolTip(
            "勾选：自动切换为 onlineTool (9列) 且不创建 SQLite 索引，确保 .sqlite 小于 25 MiB。\n"
            "不勾选：本地模式，自动创建查询索引，检索与排序速度最快。"
        )
        self.cb_web_mode.toggled.connect(self.on_web_mode_toggled)
        row1.addWidget(self.cb_web_mode)

        row1.addStretch()
        gen_layout.addLayout(row1)

        # 第二行：列预设 + 输出目录 + 文件名 + 操作按钮
        row2 = QHBoxLayout()
        row2.addWidget(QLabel("列预设:"))
        self.combo_preset = QComboBox()
        self.combo_preset.addItems(list(COLUMN_PRESETS.keys()) + ["自定义"])
        self.combo_preset.currentTextChanged.connect(self.on_preset_changed)
        row2.addWidget(self.combo_preset)

        row2.addSpacing(10)
        row2.addWidget(QLabel("输出目录:"))
        self.edit_out_dir = QLineEdit("./")
        self.edit_out_dir.setMinimumWidth(140)
        row2.addWidget(self.edit_out_dir)

        self.btn_choose_dir = QPushButton("选择目录...")
        self.btn_choose_dir.clicked.connect(self.choose_output_dir)
        row2.addWidget(self.btn_choose_dir)

        row2.addSpacing(10)
        row2.addWidget(QLabel("文件名:"))
        self.edit_filename = QLineEdit("ionic_data.sqlite")
        self.edit_filename.setMinimumWidth(160)
        row2.addWidget(self.edit_filename)

        row2.addSpacing(10)
        self.btn_generate = QPushButton("生成数据库文件")
        self.btn_generate.setStyleSheet("font-weight: bold; padding: 5px 14px;")
        self.btn_generate.clicked.connect(self.start_generate_db)
        row2.addWidget(self.btn_generate)

        self.btn_open_existing = QPushButton("打开已有数据库")
        self.btn_open_existing.clicked.connect(self.open_existing_db)
        row2.addWidget(self.btn_open_existing)

        gen_layout.addLayout(row2)

        # 第三行：14 列自定义勾选网格 (2行 x 7列)
        col_grid = QGridLayout()
        col_grid.setHorizontalSpacing(14)
        col_grid.setVerticalSpacing(4)
        self.col_checkboxes = {}
        for idx, col_name in enumerate(ALL_COL_NAMES):
            cb = QCheckBox(col_name)
            cb.setChecked(True)
            cb.toggled.connect(self.on_column_checkbox_toggled)
            self.col_checkboxes[col_name] = cb
            col_grid.addWidget(cb, idx // 7, idx % 7)
        gen_layout.addLayout(col_grid)

        top_layout.addWidget(gen_group)

        # --- 2) 数据库查询过滤 ---
        query_group = QGroupBox("2. 数据库查询过滤（留空表示不限制，支持点击表头排序）")
        query_layout = QHBoxLayout(query_group)

        query_layout.addWidget(QLabel("快捷查询:"))
        self.edit_quick = QLineEdit()
        self.edit_quick.setPlaceholderText("如 208Pb79(0) / 208Pb79 / 208Pb / Pb79(1)")
        self.edit_quick.setMinimumWidth(240)
        self.edit_quick.returnPressed.connect(self.apply_quick_query)
        query_layout.addWidget(self.edit_quick)

        query_layout.addSpacing(10)
        query_layout.addWidget(QLabel("A:"))
        self.edit_a = QLineEdit()
        self.edit_a.setFixedWidth(70)
        self.edit_a.setPlaceholderText("如 208")
        self.edit_a.returnPressed.connect(self.apply_field_filter)
        query_layout.addWidget(self.edit_a)

        query_layout.addWidget(QLabel("Element:"))
        self.edit_el = QLineEdit()
        self.edit_el.setFixedWidth(70)
        self.edit_el.setPlaceholderText("如 Pb")
        self.edit_el.returnPressed.connect(self.apply_field_filter)
        query_layout.addWidget(self.edit_el)

        query_layout.addWidget(QLabel("Q:"))
        self.edit_q = QLineEdit()
        self.edit_q.setFixedWidth(70)
        self.edit_q.setPlaceholderText("如 79")
        self.edit_q.returnPressed.connect(self.apply_field_filter)
        query_layout.addWidget(self.edit_q)

        query_layout.addWidget(QLabel("ISOMERIC:"))
        self.edit_iso = QLineEdit()
        self.edit_iso.setFixedWidth(60)
        self.edit_iso.setPlaceholderText("如 0")
        self.edit_iso.returnPressed.connect(self.apply_field_filter)
        query_layout.addWidget(self.edit_iso)

        self.btn_search = QPushButton("查询")
        self.btn_search.clicked.connect(self.on_search_clicked)
        query_layout.addWidget(self.btn_search)

        self.btn_reset = QPushButton("重置")
        self.btn_reset.clicked.connect(self.reset_filter)
        query_layout.addWidget(self.btn_reset)

        query_layout.addStretch()
        top_layout.addWidget(query_group)

        splitter.addWidget(top_widget)

        # ==================== 下半部分：数据表格 ====================
        bottom_widget = QWidget()
        bottom_layout = QVBoxLayout(bottom_widget)
        bottom_layout.setContentsMargins(4, 4, 4, 4)

        self.table_view = QTableView()
        self.table_view.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table_view.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table_view.setAlternatingRowColors(True)
        self.table_view.setSortingEnabled(True)
        self.table_view.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.table_view.horizontalHeader().setStretchLastSection(True)
        bottom_layout.addWidget(self.table_view)

        splitter.addWidget(bottom_widget)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)

        # 状态栏
        self.status_bar = QStatusBar()
        self.setStatusBar(self.status_bar)
        self.status_bar.showMessage("就绪：请选择 NUBASE 版本生成数据库，或直接打开已有 .sqlite/.db 文件。")

        # 收集生成期间需要禁用的控件
        self.config_widgets = [
            self.combo_version,
            self.cb_web_mode,
            self.combo_preset,
            self.edit_out_dir,
            self.btn_choose_dir,
            self.edit_filename,
            self.btn_generate,
            self.btn_open_existing,
            *self.col_checkboxes.values(),
        ]

    # --------------------------------------------------------------------------
    # 配置区交互联动
    # --------------------------------------------------------------------------
    def on_web_mode_toggled(self, checked: bool):
        if checked:
            self.combo_preset.setCurrentText("onlineTool (9列)")
            if not self.edit_filename.text().strip():
                self.edit_filename.setText("ionic_data.sqlite")
            self.status_bar.showMessage("已切换为网页端模式：自动选用 onlineTool (9列) 且跳过索引创建。")
        else:
            self.combo_preset.setCurrentText("全部列 (Full, 14列)")
            self.status_bar.showMessage("已切换为本地模式：自动选用全部 14 列并创建查询索引。")

    def on_preset_changed(self, preset_name: str):
        if preset_name not in COLUMN_PRESETS:
            return
        self._syncing_preset = True
        target_cols = set(COLUMN_PRESETS[preset_name])
        for col_name, cb in self.col_checkboxes.items():
            cb.setChecked(col_name in target_cols)
        self._syncing_preset = False

    def on_column_checkbox_toggled(self):
        if self._syncing_preset:
            return
        selected = [c for c in ALL_COL_NAMES if self.col_checkboxes[c].isChecked()]
        matched_preset = None
        for pname, pcols in COLUMN_PRESETS.items():
            if selected == pcols:
                matched_preset = pname
                break
        self.combo_preset.blockSignals(True)
        self.combo_preset.setCurrentText(matched_preset if matched_preset else "自定义")
        self.combo_preset.blockSignals(False)

    def choose_output_dir(self):
        d = QFileDialog.getExistingDirectory(self, "选择输出目录", self.edit_out_dir.text().strip() or "./")
        if d:
            self.edit_out_dir.setText(d)

    def set_config_enabled(self, enabled: bool):
        for w in self.config_widgets:
            w.setEnabled(enabled)

    # --------------------------------------------------------------------------
    # 数据库生成流程
    # --------------------------------------------------------------------------
    def start_generate_db(self):
        selected_cols = [c for c in ALL_COL_NAMES if self.col_checkboxes[c].isChecked()]
        if not selected_cols:
            QMessageBox.warning(self, "提示", "请至少勾选一列！")
            return

        filename = self.edit_filename.text().strip()
        if not filename:
            QMessageBox.warning(self, "提示", "输出文件名不能为空！")
            return

        out_dir = self.edit_out_dir.text().strip() or "./"
        output_path = os.path.join(out_dir, filename)

        ver_key = self.combo_version.currentText()
        year, nubase_file = NUBASE_FILES[ver_key]
        nubase_path = os.path.join(NUBASE_DIR, nubase_file)

        if not os.path.exists(nubase_path):
            QMessageBox.critical(self, "文件缺失", f"找不到源数据文件：\n{os.path.abspath(nubase_path)}")
            return
        if not os.path.exists(BINDING_ENERGY_CSV):
            QMessageBox.critical(self, "文件缺失", f"找不到结合能文件：\n{os.path.abspath(BINDING_ENERGY_CSV)}")
            return

        # 释放旧连接，防止覆盖同名 .sqlite 时报文件占用错误
        self.close_current_db()

        create_indexes = not self.cb_web_mode.isChecked()
        mode_str = "网页端模式 (无索引)" if self.cb_web_mode.isChecked() else "本地模式 (带索引)"

        self.set_config_enabled(False)
        self.status_bar.showMessage(f"正在生成数据库 ({ver_key}, {mode_str})...")

        self.worker = BuildWorker(
            nubase_path=nubase_path,
            binding_csv=BINDING_ENERGY_CSV,
            year=year,
            columns=selected_cols,
            output_path=output_path,
            create_indexes=create_indexes,
        )
        self.worker.finished_sig.connect(self.on_generate_finished)
        self.worker.error_sig.connect(self.on_generate_error)
        self.worker.start()

    def on_generate_finished(self, info: dict):
        self.set_config_enabled(True)
        out_path = info["output_path"]
        size_mib = info["size_mib"]
        mode_tag = "本地模式/带索引" if info["create_indexes"] else "网页端模式/无索引"

        self.load_database(out_path)

        msg = (
            f"生成完成 [{mode_tag}]：{os.path.basename(out_path)} | "
            f"{info['rows']:,} 条记录, {info['cols']} 列 | "
            f"体积 {size_mib:.2f} MiB | 耗时 {info['elapsed']:.2f} s"
        )
        self.status_bar.showMessage(msg)

        if not info["create_indexes"] and size_mib >= CF_PAGES_LIMIT_MIB:
            QMessageBox.warning(
                self,
                "体积提醒",
                f"当前生成的 .sqlite 体积为 {size_mib:.2f} MiB，已超过 Cloudflare Pages 的 {CF_PAGES_LIMIT_MIB:.0f} MiB 限制。\n"
                "建议减少勾选的列数后重新生成。",
            )

    def on_generate_error(self, err_msg: str):
        self.set_config_enabled(True)
        self.status_bar.showMessage("生成数据库失败。")
        QMessageBox.critical(self, "生成失败", f"生成数据库时出错：\n{err_msg}")

    # --------------------------------------------------------------------------
    # 数据库打开、释放与查询
    # --------------------------------------------------------------------------
    def open_existing_db(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "打开已有 SQLite 数据库", "./", "SQLite Database (*.sqlite *.db *.sqlite3);;All Files (*)"
        )
        if path:
            self.load_database(path)

    def close_current_db(self):
        self.table_view.setModel(None)
        if self.model is not None:
            self.model.clear()
            self.model = None  # 无父对象，此处会立即析构 C++ 底层模型与查询句柄
        if self.db is not None and self.db.isOpen():
            self.db.close()    # 释放 .sqlite 文件锁，但保留连接对象复用
        self.current_db_path = None
        self.current_db_columns = set() 

    def load_database(self, db_path: str):
        self.close_current_db()

        # 复用同一个 QSqlDatabase 连接，不再反复 addDatabase / removeDatabase
        if self.db is None:
            if QSqlDatabase.contains(self.DB_CONN_NAME):
                self.db = QSqlDatabase.database(self.DB_CONN_NAME)
            else:
                self.db = QSqlDatabase.addDatabase("QSQLITE", self.DB_CONN_NAME)

        self.db.setDatabaseName(db_path)
        if not self.db.open():
            QMessageBox.critical(self, "打开失败", f"无法打开数据库：\n{db_path}")
            return

        self.current_db_path = db_path
        # 关键修复：parent 设为 None，确保 close_current_db 时能立刻释放底层引用
        self.model = QSqlTableModel(None, self.db)
        self.model.setTable("IONICDATA")
        self.model.setEditStrategy(QSqlTableModel.OnManualSubmit)
        self.model.select()

        # 获取当前数据库实际包含的列，自动禁用缺失列对应的查询框
        rec = self.model.record()
        self.current_db_columns = {rec.fieldName(i).upper() for i in range(rec.count())}
        self.edit_a.setEnabled("A" in self.current_db_columns)
        self.edit_el.setEnabled("ELEMENT" in self.current_db_columns)
        self.edit_q.setEnabled("Q" in self.current_db_columns)
        self.edit_iso.setEnabled("ISOMERIC" in self.current_db_columns)

        self.table_view.setModel(self.model)
        self.table_view.resizeColumnsToContents()
        self.update_match_count("")

    def on_search_clicked(self):
        if self.edit_quick.text().strip():
            self.apply_quick_query()
        else:
            self.apply_field_filter()

    def apply_quick_query(self):
        text = self.edit_quick.text().strip()
        if not text:
            self.apply_field_filter()
            return

        m = ION_QUERY_RE.match(text)
        if not m:
            QMessageBox.warning(
                self,
                "格式无法解析",
                f"无法解析快捷输入 '{text}'。\n"
                "支持格式示例：208Pb79(0)、208Pb79、208Pb、Pb79、Pb79(1)、Pb。",
            )
            return

        self.edit_a.setText(m.group("A") or "")
        self.edit_el.setText(m.group("EL") or "")
        self.edit_q.setText(m.group("Q") or "")
        self.edit_iso.setText(m.group("ISO") or "")
        self.apply_field_filter()

    def apply_field_filter(self):
        if self.model is None:
            return

        clauses = []
        a_txt = self.edit_a.text().strip()
        el_txt = self.edit_el.text().strip()
        q_txt = self.edit_q.text().strip()
        iso_txt = self.edit_iso.text().strip()

        if a_txt and "A" in self.current_db_columns:
            if not a_txt.isdigit():
                QMessageBox.warning(self, "输入错误", "A 必须为整数！")
                return
            clauses.append(f"A = {int(a_txt)}")

        if el_txt and "ELEMENT" in self.current_db_columns:
            safe_el = el_txt.replace("'", "''")
            clauses.append(f"ELEMENT = '{safe_el}' COLLATE NOCASE")

        if q_txt and "Q" in self.current_db_columns:
            if not q_txt.isdigit():
                QMessageBox.warning(self, "输入错误", "Q 必须为整数！")
                return
            clauses.append(f"Q = {int(q_txt)}")

        if iso_txt and "ISOMERIC" in self.current_db_columns:
            safe_iso = iso_txt.replace("'", "''")
            clauses.append(f"ISOMERIC = '{safe_iso}'")

        filter_str = " AND ".join(clauses)
        self.model.setFilter(filter_str)
        self.model.select()
        self.update_match_count(filter_str)

    def reset_filter(self):
        self.edit_quick.clear()
        self.edit_a.clear()
        self.edit_el.clear()
        self.edit_q.clear()
        self.edit_iso.clear()
        if self.model is not None:
            self.model.setFilter("")
            self.model.select()
            self.update_match_count("")

    def update_match_count(self, filter_str: str):
        if self.db is None or not self.db.isOpen():
            return
        sql = "SELECT COUNT(*) FROM IONICDATA"
        if filter_str:
            sql += f" WHERE {filter_str}"
        q = QSqlQuery(self.db)
        if q.exec_(sql) and q.next():
            cnt = q.value(0)
            size_mib = os.path.getsize(self.current_db_path) / (1024 * 1024)
            self.status_bar.showMessage(
                f"当前数据库: {os.path.basename(self.current_db_path)} ({size_mib:.2f} MiB) | 共匹配 {cnt:,} 条记录"
            )
        q.finish()

    def closeEvent(self, event):
        self.close_current_db()
        super().closeEvent(event)


if __name__ == "__main__":
    app = QApplication(sys.argv)
    win = NubaseDbGui()
    win.show()
    sys.exit(app.exec_())
