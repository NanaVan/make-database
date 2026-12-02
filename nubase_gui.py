#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
NUBASE Ionic Mass Database Generator & Viewer (PyQt5)
- Supports NUBASE 1997 / 2003 / 2012 / 2016 / 2020 / 2026
- Background QThread generation with automatic SQLite indexing
- Preset (Full / onlineTool) and custom column export
- Quick ion-string parser + 4-field independent filter + column sorting
"""

import os
import platform
import re
import sqlite3
import sys
import time

import pandas as pd
from PyQt5.QtCore import Qt, QThread, pyqtSignal
from PyQt5.QtGui import QFont
from PyQt5.QtSql import QSqlDatabase, QSqlQuery, QSqlTableModel
from PyQt5.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QFileDialog,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QStatusBar,
    QTableView,
    QVBoxLayout,
    QWidget,
)

# ==============================================================================
# Core Constants & NUBASE Configuration
# ==============================================================================
ME_U = 5.485799090441e-4       # CODATA 2022 electron mass in u
KEV_TO_U = 1.07354410083e-6    # CODATA 2022 u per 1 keV

NUBASE_DIR = "./nubase-files"
BINDING_ENERGY_CSV = "./binding_energy.csv"

# Dropdown label -> (year, filename)
NUBASE_FILES = {
    "NUBASE2026": ("2026", "nubase.mas26.txt"),
    "NUBASE2020": ("2020", "nubase_4.mas20.txt"),
    "NUBASE2016": ("2016", "nubtab16d.asc"),
    "NUBASE2012": ("2012", "nubtab12.asc"),
    "NUBASE2003": ("2003", "nubtab03.txt"),
    "NUBASE1997": ("1997", "nubtab97.asc"),
}

Z_TO_ELEMENT = {
    0: "n", 1: "H", 2: "He", 3: "Li", 4: "Be", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 10: "Ne",
    11: "Na", 12: "Mg", 13: "Al", 14: "Si", 15: "P", 16: "S", 17: "Cl", 18: "Ar", 19: "K", 20: "Ca",
    21: "Sc", 22: "Ti", 23: "V", 24: "Cr", 25: "Mn", 26: "Fe", 27: "Co", 28: "Ni", 29: "Cu", 30: "Zn",
    31: "Ga", 32: "Ge", 33: "As", 34: "Se", 35: "Br", 36: "Kr", 37: "Rb", 38: "Sr", 39: "Y", 40: "Zr",
    41: "Nb", 42: "Mo", 43: "Tc", 44: "Ru", 45: "Rh", 46: "Pd", 47: "Ag", 48: "Cd", 49: "In", 50: "Sn",
    51: "Sb", 52: "Te", 53: "I", 54: "Xe", 55: "Cs", 56: "Ba", 57: "La", 58: "Ce", 59: "Pr", 60: "Nd",
    61: "Pm", 62: "Sm", 63: "Eu", 64: "Gd", 65: "Tb", 66: "Dy", 67: "Ho", 68: "Er", 69: "Tm", 70: "Yb",
    71: "Lu", 72: "Hf", 73: "Ta", 74: "W", 75: "Re", 76: "Os", 77: "Ir", 78: "Pt", 79: "Au", 80: "Hg",
    81: "Tl", 82: "Pb", 83: "Bi", 84: "Po", 85: "At", 86: "Rn", 87: "Fr", 88: "Ra", 89: "Ac", 90: "Th",
    91: "Pa", 92: "U", 93: "Np", 94: "Pu", 95: "Am", 96: "Cm", 97: "Bk", 98: "Cf", 99: "Es", 100: "Fm",
    101: "Md", 102: "No", 103: "Lr", 104: "Rf", 105: "Db", 106: "Sg", 107: "Bh", 108: "Hs", 109: "Mt", 110: "Ds",
    111: "Rg", 112: "Cn", 113: "Nh", 114: "Fl", 115: "Mc", 116: "Lv", 117: "Ts", 118: "Og",
}

NUBASE_SCHEMAS = {
    "1997": {"mass": (18, 29), "dmass": (29, 38), "halflife": (60, 71), "jpi": (79, 93), "decay": (106, None)},
    "2003": {"mass": (18, 29), "dmass": (29, 38), "halflife": (60, 71), "jpi": (79, 93), "decay": (106, None)},
    "2012": {"mass": (18, 29), "dmass": (29, 38), "halflife": (60, 71), "jpi": (79, 93), "decay": (110, None)},
    "2016": {"mass": (18, 29), "dmass": (29, 38), "halflife": (60, 71), "jpi": (79, 93), "decay": (110, None)},
    "2020": {"mass": (18, 31), "dmass": (31, 42), "halflife": (69, 80), "jpi": (88, 102), "decay": (119, None)},
    "2026": {"mass": (18, 31), "dmass": (31, 42), "halflife": (69, 80), "jpi": (88, 102), "decay": (119, None)},
}

COLUMN_DEFS = {
    "A":              "INT         NOT NULL",
    "ELEMENT":        "CHAR(2)     NOT NULL",
    "Q":              "INT         NOT NULL",
    "Z":              "INT         NOT NULL",
    "N":              "INT         NOT NULL",
    "ISOMERIC":       "CHAR(1)     NOT NULL",
    "TYPE":           "TEXT        NOT NULL",
    "MASS":           "DOUBLE",
    "MASSACC":        "REAL",
    "BINDING_ENERGY": "DOUBLE",
    "SOURCE":         "TEXT",
    "JPI":            "TEXT",
    "HALFLIFE":       "TEXT",
    "DECAYMODE":      "TEXT",
}

COLUMN_PRESETS = {
    "全部列 (Full - 14列)": list(COLUMN_DEFS.keys()),
    "onlineTool (9列)": ["A", "ELEMENT", "Q", "Z", "N", "ISOMERIC", "TYPE", "MASS", "HALFLIFE"],
}

MIX_PATTERN = re.compile(r"\b(?:sp|fs|ad)?mix\b", re.IGNORECASE)

# Quick query parser: AElement / AElementQ / AElementQ(ISOMERIC) / ElementQ / ElementQ(ISOMERIC) / Element
ION_QUERY_RE = re.compile(
    r"^\s*(?P<A>\d+)?\s*(?P<EL>[A-Za-z]{1,2})\s*(?P<Q>\d+)?(?:\s*\(\s*(?P<ISO>[0-9A-Za-z])\s*\))?\s*\+?\s*$"
)


# ==============================================================================
# Core Database Generation Logic
# ==============================================================================
def get_ion_type(electron_count: int) -> str:
    if electron_count == 0:
        return "bare"
    return f"{Z_TO_ELEMENT[electron_count]}-like"


def load_binding_energy_map(csv_path: str) -> dict:
    df = pd.read_csv(csv_path, comment="#")
    be_map = {}
    for el, q, val in zip(df["Element"], df["Q"], df["Binding Energy"]):
        be_map[(str(el).strip(), int(q))] = float(val)
    return be_map


def parse_half_life(raw_hl: str) -> str:
    stubs = raw_hl.split()
    if not stubs:
        return "n/a"
    hl = stubs[0].rstrip("#")
    if hl and hl[-1].isdigit() and len(stubs) > 1:
        hl += " " + stubs[1]
    return hl


def build_nubase_db(
    nubase_path: str,
    binding_csv: str,
    year: str,
    selected_cols: list,
    db_path: str,
    table_name: str = "IONICDATA",
) -> dict:
    t0 = time.perf_counter()

    if not os.path.exists(nubase_path):
        raise FileNotFoundError(f"找不到 NUBASE 数据文件：{nubase_path}")
    if not os.path.exists(binding_csv):
        raise FileNotFoundError(f"找不到电子结合能文件：{binding_csv}")
    if not selected_cols:
        raise ValueError("请至少选择一列进行导出。")

    schema = NUBASE_SCHEMAS[str(year)]
    parent_dir = os.path.dirname(os.path.abspath(db_path))
    if parent_dir:
        os.makedirs(parent_dir, exist_ok=True)
    if os.path.exists(db_path):
        os.remove(db_path)

    be_map = load_binding_energy_map(binding_csv)

    s_mass = slice(*schema["mass"])
    s_dmass = slice(*schema["dmass"])
    s_hl = slice(*schema["halflife"])
    s_jpi = slice(*schema["jpi"])
    s_decay = slice(*schema["decay"])

    rows_to_insert = []
    skipped = {"non_exist": 0, "mix": 0, "no_mass": 0, "no_be": 0}

    with open(nubase_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.strip() or line.lstrip().startswith("#"):
                continue

            if "non-exist" in line:
                skipped["non_exist"] += 1
                continue
            jpi_raw = line[s_jpi]
            if MIX_PATTERN.search(jpi_raw) or MIX_PATTERN.search(line[s_hl]):
                skipped["mix"] += 1
                continue

            A = int(line[:3])
            Z = int(line[4:7])
            isomer_state = line[7]
            element = Z_TO_ELEMENT[Z]

            mass_tokens = line[s_mass].split()
            dmass_tokens = line[s_dmass].split()
            if not mass_tokens:
                skipped["no_mass"] += 1
                continue

            mass_str = mass_tokens[0]
            try:
                if mass_str.endswith("#"):
                    atom_mass = A + float(mass_str[:-1]) * KEV_TO_U
                    source = "estimated"
                else:
                    atom_mass = A + float(mass_str) * KEV_TO_U
                    source = "measured"
            except ValueError:
                skipped["no_mass"] += 1
                continue

            mass_acc = None
            if dmass_tokens:
                try:
                    mass_acc = float(dmass_tokens[0].rstrip("#")) * KEV_TO_U
                except ValueError:
                    mass_acc = None

            half_life = parse_half_life(line[s_hl])
            jpi_base = ",".join(jpi_raw.split())
            decay_base = line[s_decay].strip()

            if Z > 0 and (element, 0) not in be_map:
                skipped["no_be"] += 1
                continue

            Q = Z
            b0 = be_map.get((element, 0), 0.0)

            while True:
                if Z == 0 and Q == 0:
                    ion_mass = atom_mass
                    be_ev = 0.0
                    jpi = jpi_base
                    decay_mode = decay_base
                elif Q == Z:
                    be_ev = b0
                    ion_mass = atom_mass - Q * ME_U + (be_ev / 1e3) * KEV_TO_U
                    jpi = jpi_base
                    decay_mode = decay_base
                elif Q > 0 and (element, Q) in be_map:
                    be_ev = b0 - be_map[(element, Q)]
                    ion_mass = atom_mass - Q * ME_U + (be_ev / 1e3) * KEV_TO_U
                    jpi = ""
                    decay_mode = ""
                else:
                    break

                record = {
                    "A": A,
                    "ELEMENT": element,
                    "Q": Q,
                    "Z": Z,
                    "N": A - Z,
                    "ISOMERIC": isomer_state,
                    "TYPE": get_ion_type(Z - Q),
                    "MASS": ion_mass,
                    "MASSACC": mass_acc,
                    "BINDING_ENERGY": be_ev,
                    "SOURCE": source,
                    "JPI": jpi,
                    "HALFLIFE": half_life,
                    "DECAYMODE": decay_mode,
                }
                rows_to_insert.append(tuple(record[col] for col in selected_cols))
                Q -= 1

    conn = sqlite3.connect(db_path)
    c = conn.cursor()
    col_schema_sql = ",\n    ".join(f"{col} {COLUMN_DEFS[col]}" for col in selected_cols)
    c.execute(f"CREATE TABLE {table_name} (\n    {col_schema_sql}\n);")

    placeholders = ", ".join(["?"] * len(selected_cols))
    col_names_sql = ", ".join(selected_cols)
    c.executemany(
        f"INSERT INTO {table_name} ({col_names_sql}) VALUES ({placeholders})",
        rows_to_insert,
    )

    # Create indexes on commonly queried columns for fast filtering & sorting
    col_set = set(selected_cols)
    if "A" in col_set:
        c.execute(f"CREATE INDEX idx_a ON {table_name} (A);")
    if "ELEMENT" in col_set:
        c.execute(f"CREATE INDEX idx_el ON {table_name} (ELEMENT COLLATE NOCASE);")
    if "Q" in col_set:
        c.execute(f"CREATE INDEX idx_q ON {table_name} (Q);")
    if {"A", "ELEMENT", "Q"}.issubset(col_set):
        c.execute(f"CREATE INDEX idx_a_el_q ON {table_name} (A, ELEMENT COLLATE NOCASE, Q);")

    conn.commit()
    conn.close()

    return {
        "db_path": db_path,
        "rows": len(rows_to_insert),
        "cols": len(selected_cols),
        "elapsed": time.perf_counter() - t0,
        "skipped": skipped,
    }


# ==============================================================================
# Background Worker Thread
# ==============================================================================
class GenerateDBWorker(QThread):
    finished_sig = pyqtSignal(dict)
    error_sig = pyqtSignal(str)

    def __init__(self, nubase_path, binding_csv, year, selected_cols, db_path):
        super().__init__()
        self.nubase_path = nubase_path
        self.binding_csv = binding_csv
        self.year = year
        self.selected_cols = selected_cols
        self.db_path = db_path

    def run(self):
        try:
            result = build_nubase_db(
                nubase_path=self.nubase_path,
                binding_csv=self.binding_csv,
                year=self.year,
                selected_cols=self.selected_cols,
                db_path=self.db_path,
            )
            self.finished_sig.emit(result)
        except Exception as e:
            self.error_sig.emit(str(e))


# ==============================================================================
# Main GUI Window
# ==============================================================================
class NubaseDatabaseGUI(QMainWindow):
    DB_CONN_NAME = "nubase_viewer_conn"

    def __init__(self):
        super().__init__()
        self.setWindowTitle("NUBASE Nuclear DataBase Generator & Viewer")
        self.resize(1180, 780)
        self.apply_global_font()

        self.model = None
        self.current_db_path = None
        self.current_table_cols = set()
        self.worker = None
        self._syncing_preset = False

        self.init_ui()

    def apply_global_font(self):
        curr_system = platform.system()
        if curr_system == "Windows":
            font_family = ["Consolas", "Microsoft YaHei UI", "Courier New"]
        elif curr_system == "Darwin":
            font_family = ["Menlo", "Monaco", "PingFang SC", "Heiti SC"]
        else:
            font_family = ["Ubuntu Mono", "DejaVu Sans Mono", "Noto Sans CJK SC", "WenQuanYi Zen Hei"]
        font = QFont()
        font.setFamilies(font_family)
        font.setPointSize(10)
        QApplication.instance().setFont(font)

    def init_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QVBoxLayout(central)
        main_layout.setSpacing(8)

        # ------------------------------------------------------------------
        # Upper Panel 1: Database Generation Controls
        # ------------------------------------------------------------------
        self.gen_group = QGroupBox("数据库生成配置 (Database Generator)")
        gen_layout = QVBoxLayout(self.gen_group)
        gen_layout.setSpacing(6)

        # Row 1: NUBASE version + Preset + Output Dir + Output Filename
        row1 = QHBoxLayout()
        row1.addWidget(QLabel("NUBASE 版本:"))
        self.combo_nubase = QComboBox()
        self.combo_nubase.addItems(list(NUBASE_FILES.keys()))
        self.combo_nubase.setMinimumWidth(120)
        row1.addWidget(self.combo_nubase)

        row1.addSpacing(12)
        row1.addWidget(QLabel("列模板:"))
        self.combo_preset = QComboBox()
        self.combo_preset.addItems(list(COLUMN_PRESETS.keys()) + ["自定义 (Custom)"])
        self.combo_preset.setMinimumWidth(175)
        row1.addWidget(self.combo_preset)

        row1.addSpacing(12)
        row1.addWidget(QLabel("输出目录:"))
        self.edit_out_dir = QLineEdit(".")
        self.edit_out_dir.setMinimumWidth(140)
        row1.addWidget(self.edit_out_dir, stretch=1)
        self.btn_choose_dir = QPushButton("选择目录")
        row1.addWidget(self.btn_choose_dir)

        row1.addSpacing(12)
        row1.addWidget(QLabel("文件名:"))
        self.edit_filename = QLineEdit("ionic_data.sqlite")
        self.edit_filename.setMinimumWidth(170)
        self.edit_filename.setToolTip("支持自定义名称与后缀，例如 ionic_data_2026.sqlite 或 ionic_data_2026.db")
        row1.addWidget(self.edit_filename)
        gen_layout.addLayout(row1)

        # Row 2: 14 Column Checkboxes (2 rows x 7 cols)
        cols_grid = QGridLayout()
        cols_grid.setHorizontalSpacing(14)
        cols_grid.setVerticalSpacing(4)
        self.col_checkboxes = {}
        all_cols = list(COLUMN_DEFS.keys())
        for idx, col in enumerate(all_cols):
            cb = QCheckBox(col)
            cb.setChecked(True)
            cb.stateChanged.connect(self.on_column_checkbox_changed)
            self.col_checkboxes[col] = cb
            cols_grid.addWidget(cb, idx // 7, idx % 7)
        gen_layout.addLayout(cols_grid)

        # Row 3: Action Buttons
        row3 = QHBoxLayout()
        self.lbl_source_info = QLabel()
        self.lbl_source_info.setStyleSheet("color: #666666;")
        row3.addWidget(self.lbl_source_info, stretch=1)

        self.btn_open_db = QPushButton("打开已有数据库")
        self.btn_generate = QPushButton("生成数据库文件")
        self.btn_generate.setMinimumWidth(140)
        self.btn_generate.setStyleSheet("font-weight: bold; padding: 5px 12px;")
        row3.addWidget(self.btn_open_db)
        row3.addWidget(self.btn_generate)
        gen_layout.addLayout(row3)

        main_layout.addWidget(self.gen_group)

        # ------------------------------------------------------------------
        # Upper Panel 2: Query / Filter Controls
        # ------------------------------------------------------------------
        self.query_group = QGroupBox("表格查询 (Query Filter)")
        query_layout = QHBoxLayout(self.query_group)
        query_layout.setSpacing(8)

        query_layout.addWidget(QLabel("快捷查询:"))
        self.edit_quick = QLineEdit()
        self.edit_quick.setPlaceholderText("如 208Pb79(0) / 208Pb79 / 208Pb / Pb79(1)")
        self.edit_quick.setMinimumWidth(240)
        query_layout.addWidget(self.edit_quick, stretch=2)

        query_layout.addWidget(QLabel("A:"))
        self.edit_a = QLineEdit()
        self.edit_a.setPlaceholderText("如 208")
        self.edit_a.setMaximumWidth(75)
        query_layout.addWidget(self.edit_a)

        query_layout.addWidget(QLabel("Element:"))
        self.edit_el = QLineEdit()
        self.edit_el.setPlaceholderText("如 Pb")
        self.edit_el.setMaximumWidth(75)
        query_layout.addWidget(self.edit_el)

        query_layout.addWidget(QLabel("Q:"))
        self.edit_q = QLineEdit()
        self.edit_q.setPlaceholderText("如 79")
        self.edit_q.setMaximumWidth(75)
        query_layout.addWidget(self.edit_q)

        query_layout.addWidget(QLabel("ISOMERIC:"))
        self.edit_iso = QLineEdit()
        self.edit_iso.setPlaceholderText("如 0")
        self.edit_iso.setMaximumWidth(65)
        query_layout.addWidget(self.edit_iso)

        self.btn_query = QPushButton("查询")
        self.btn_reset = QPushButton("重置")
        query_layout.addWidget(self.btn_query)
        query_layout.addWidget(self.btn_reset)

        main_layout.addWidget(self.query_group)

        # ------------------------------------------------------------------
        # Lower Panel: Database Table View
        # ------------------------------------------------------------------
        self.table_view = QTableView()
        self.table_view.setSortingEnabled(True)
        self.table_view.setAlternatingRowColors(True)
        self.table_view.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table_view.setSelectionBehavior(QAbstractItemView.SelectRows)
        main_layout.addWidget(self.table_view, stretch=1)

        # ------------------------------------------------------------------
        # Status Bar
        # ------------------------------------------------------------------
        self.status_bar = QStatusBar()
        self.setStatusBar(self.status_bar)
        self.lbl_row_count = QLabel("未加载数据库")
        self.status_bar.addPermanentWidget(self.lbl_row_count)
        self.status_bar.showMessage("就绪")

        # ------------------------------------------------------------------
        # Signal Connections
        # ------------------------------------------------------------------
        self.combo_nubase.currentTextChanged.connect(self.update_source_info)
        self.combo_preset.currentTextChanged.connect(self.on_preset_changed)
        self.btn_choose_dir.clicked.connect(self.select_output_dir)
        self.btn_generate.clicked.connect(self.start_generate_db)
        self.btn_open_db.clicked.connect(self.open_existing_db)

        self.edit_quick.returnPressed.connect(self.apply_quick_query)
        self.edit_a.returnPressed.connect(self.apply_field_query)
        self.edit_el.returnPressed.connect(self.apply_field_query)
        self.edit_q.returnPressed.connect(self.apply_field_query)
        self.edit_iso.returnPressed.connect(self.apply_field_query)
        self.btn_query.clicked.connect(self.on_query_button_clicked)
        self.btn_reset.clicked.connect(self.reset_query)

        self.update_source_info()
        self.set_query_enabled(False)

    # ----------------------------------------------------------------------
    # UI State Helpers
    # ----------------------------------------------------------------------
    def update_source_info(self):
        key = self.combo_nubase.currentText()
        _, fname = NUBASE_FILES[key]
        src_path = os.path.join(NUBASE_DIR, fname)
        exists_tag = "已找到" if os.path.exists(src_path) else "未找到!"
        self.lbl_source_info.setText(f"源文件: {src_path} ({exists_tag}) | 结合能表: {BINDING_ENERGY_CSV}")

    def on_preset_changed(self, preset_name: str):
        if self._syncing_preset or preset_name not in COLUMN_PRESETS:
            return
        self._syncing_preset = True
        target_cols = set(COLUMN_PRESETS[preset_name])
        for col, cb in self.col_checkboxes.items():
            cb.setChecked(col in target_cols)
        self._syncing_preset = False

    def on_column_checkbox_changed(self):
        if self._syncing_preset:
            return
        checked_cols = [col for col, cb in self.col_checkboxes.items() if cb.isChecked()]
        self._syncing_preset = True
        matched_preset = None
        for name, cols in COLUMN_PRESETS.items():
            if checked_cols == cols:
                matched_preset = name
                break
        self.combo_preset.setCurrentText(matched_preset if matched_preset else "自定义 (Custom)")
        self._syncing_preset = False

    def select_output_dir(self):
        folder = QFileDialog.getExistingDirectory(self, "选择输出目录", self.edit_out_dir.text() or ".")
        if folder:
            self.edit_out_dir.setText(folder)

    def set_generation_controls_enabled(self, enabled: bool):
        self.gen_group.setEnabled(enabled)
        self.query_group.setEnabled(enabled and self.model is not None)

    def set_query_enabled(self, enabled: bool):
        self.query_group.setEnabled(enabled)
        if enabled:
            self.edit_a.setEnabled("A" in self.current_table_cols)
            self.edit_el.setEnabled("ELEMENT" in self.current_table_cols)
            self.edit_q.setEnabled("Q" in self.current_table_cols)
            self.edit_iso.setEnabled("ISOMERIC" in self.current_table_cols)

    # ----------------------------------------------------------------------
    # Database Generation Workflow (QThread)
    # ----------------------------------------------------------------------
    def start_generate_db(self):
        selected_cols = [col for col, cb in self.col_checkboxes.items() if cb.isChecked()]
        if not selected_cols:
            QMessageBox.warning(self, "提示", "请至少选择一列再生成数据库！")
            return

        out_dir = self.edit_out_dir.text().strip() or "."
        filename = self.edit_filename.text().strip()
        if not filename:
            QMessageBox.warning(self, "提示", "请输入输出数据库文件名！")
            return

        key = self.combo_nubase.currentText()
        year, nubase_fname = NUBASE_FILES[key]
        nubase_path = os.path.join(NUBASE_DIR, nubase_fname)
        db_path = os.path.join(out_dir, filename)

        if not os.path.exists(nubase_path):
            QMessageBox.critical(self, "文件缺失", f"未找到数据文件：\n{nubase_path}")
            return
        if not os.path.exists(BINDING_ENERGY_CSV):
            QMessageBox.critical(self, "文件缺失", f"未找到电子结合能文件：\n{BINDING_ENERGY_CSV}")
            return

        # Release current SQLite handle before overwriting target file
        self.close_current_db()

        # Disable controls & update status bar
        self.set_generation_controls_enabled(False)
        self.status_bar.showMessage("正在生成数据库...")
        self.lbl_row_count.setText("生成中...")

        self.worker = GenerateDBWorker(
            nubase_path=nubase_path,
            binding_csv=BINDING_ENERGY_CSV,
            year=year,
            selected_cols=selected_cols,
            db_path=db_path,
        )
        self.worker.finished_sig.connect(self.on_generate_finished)
        self.worker.error_sig.connect(self.on_generate_error)
        self.worker.finished.connect(self.worker.deleteLater)
        self.worker.start()

    def on_generate_finished(self, result: dict):
        self.set_generation_controls_enabled(True)
        db_path = result["db_path"]
        elapsed = result["elapsed"]
        rows = result["rows"]
        self.load_database(db_path)
        self.status_bar.showMessage(
            f"数据库生成完成：{db_path}（共 {rows:,} 条记录，耗时 {elapsed:.2f} s）"
        )

    def on_generate_error(self, err_msg: str):
        self.set_generation_controls_enabled(True)
        self.status_bar.showMessage("数据库生成失败")
        self.lbl_row_count.setText("未加载数据库")
        QMessageBox.critical(self, "生成失败", f"生成数据库时发生错误：\n{err_msg}")

    # ----------------------------------------------------------------------
    # SQLite Connection & Table Loading
    # ----------------------------------------------------------------------
    def close_current_db(self):
        self.table_view.setModel(None)
        if self.model is not None:
            self.model.clear()
            self.model = None
        if QSqlDatabase.contains(self.DB_CONN_NAME):
            db = QSqlDatabase.database(self.DB_CONN_NAME, open=False)
            if db.isOpen():
                db.close()
            del db
            QSqlDatabase.removeDatabase(self.DB_CONN_NAME)
        self.current_db_path = None
        self.current_table_cols = set()

    def open_existing_db(self):
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "打开 SQLite 数据库",
            self.edit_out_dir.text() or ".",
            "SQLite Database (*.sqlite *.db *.sqlite3);;All Files (*)",
        )
        if file_path:
            self.load_database(file_path)

    def load_database(self, db_path: str):
        self.close_current_db()

        db = QSqlDatabase.addDatabase("QSQLITE", self.DB_CONN_NAME)
        db.setDatabaseName(db_path)
        if not db.open():
            QMessageBox.critical(self, "打开失败", f"无法打开数据库：{db_path}")
            return

        self.current_db_path = db_path
        self.model = QSqlTableModel(self, db)
        self.model.setTable("IONICDATA")
        self.model.select()

        # Inspect available columns in the loaded table
        rec = self.model.record()
        self.current_table_cols = {rec.fieldName(i).upper() for i in range(rec.count())}

        self.table_view.setModel(self.model)
        self.table_view.resizeColumnsToContents()

        # Clear old filter inputs & enable query bar
        for edit in (self.edit_quick, self.edit_a, self.edit_el, self.edit_q, self.edit_iso):
            edit.clear()
        self.set_query_enabled(True)
        self.update_row_count("")
        self.status_bar.showMessage(f"已加载数据库：{db_path}")

    def update_row_count(self, where_clause: str):
        if not QSqlDatabase.contains(self.DB_CONN_NAME):
            self.lbl_row_count.setText("未加载数据库")
            return
        db = QSqlDatabase.database(self.DB_CONN_NAME)
        query = QSqlQuery(db)
        sql = "SELECT COUNT(*) FROM IONICDATA"
        if where_clause:
            sql += f" WHERE {where_clause}"
        if query.exec_(sql) and query.next():
            cnt = query.value(0)
            fname = os.path.basename(self.current_db_path or "")
            self.lbl_row_count.setText(f"{fname} | 匹配记录：{cnt:,} 条")

    # ----------------------------------------------------------------------
    # Query / Filter Logic
    # ----------------------------------------------------------------------
    def on_query_button_clicked(self):
        # If quick box has text and individual boxes are all empty, parse quick box first
        quick_text = self.edit_quick.text().strip()
        fields_empty = not any(
            e.text().strip() for e in (self.edit_a, self.edit_el, self.edit_q, self.edit_iso)
        )
        if quick_text and fields_empty:
            self.apply_quick_query()
        else:
            self.apply_field_query()

    def apply_quick_query(self):
        if self.model is None:
            return
        raw = self.edit_quick.text().strip()
        if not raw:
            self.reset_query()
            return

        m = ION_QUERY_RE.match(raw)
        if not m:
            QMessageBox.warning(
                self,
                "格式无法识别",
                f"无法解析快捷查询 '{raw}'。\n\n支持格式示例：\n"
                "• 208Pb (AElement)\n"
                "• 208Pb79 (AElementQ)\n"
                "• 208Pb79(0) (AElementQ(ISOMERIC))\n"
                "• Pb79 (ElementQ)\n"
                "• Pb79(1) (ElementQ(ISOMERIC))\n\n"
                "如需查询 A 和 Q 等任意组合，请直接填写右侧对应输入框。",
            )
            return

        self.edit_a.setText(m.group("A") or "")
        self.edit_el.setText(m.group("EL") or "")
        self.edit_q.setText(m.group("Q") or "")
        self.edit_iso.setText(m.group("ISO") or "")
        self.apply_field_query()

    def apply_field_query(self):
        if self.model is None:
            return

        conditions = []

        a_str = self.edit_a.text().strip()
        if a_str and "A" in self.current_table_cols:
            try:
                conditions.append(f"A = {int(a_str)}")
            except ValueError:
                QMessageBox.warning(self, "输入错误", f"A 必须为整数，当前输入：'{a_str}'")
                return

        el_str = self.edit_el.text().strip()
        if el_str and "ELEMENT" in self.current_table_cols:
            el_safe = el_str.replace("'", "''")
            conditions.append(f"ELEMENT = '{el_safe}' COLLATE NOCASE")

        q_str = self.edit_q.text().strip()
        if q_str and "Q" in self.current_table_cols:
            try:
                conditions.append(f"Q = {int(q_str)}")
            except ValueError:
                QMessageBox.warning(self, "输入错误", f"Q 必须为整数，当前输入：'{q_str}'")
                return

        iso_str = self.edit_iso.text().strip()
        if iso_str and "ISOMERIC" in self.current_table_cols:
            iso_safe = iso_str.replace("'", "''")
            conditions.append(f"ISOMERIC = '{iso_safe}'")

        where_clause = " AND ".join(conditions)
        self.model.setFilter(where_clause)
        self.model.select()
        self.update_row_count(where_clause)

    def reset_query(self):
        if self.model is None:
            return
        for edit in (self.edit_quick, self.edit_a, self.edit_el, self.edit_q, self.edit_iso):
            edit.clear()
        self.model.setFilter("")
        self.model.select()
        self.update_row_count("")

    def closeEvent(self, event):
        self.close_current_db()
        super().closeEvent(event)


def main():
    app = QApplication(sys.argv)
    win = NubaseDatabaseGUI()
    win.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
