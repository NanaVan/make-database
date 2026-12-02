#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Universal NUBASE -> SQLite ionic mass database generator.
Supports NUBASE 1997, 2003, 2012, 2016, 2020, and 2026 formats.
"""

import argparse
import os
import re
import sqlite3
import time
import pandas as pd

# CODATA 2022 constants
ME_U = 5.485799090441e-4       # electron mass in u
KEV_TO_U = 1.07354410083e-6    # u per 1 keV

# Z -> Element symbol (0..118)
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

# Fixed-width column schemas (0-based slices) for different NUBASE eras
NUBASE_SCHEMAS = {
    "1997": {
        "mass": (18, 29),
        "dmass": (29, 38),
        "halflife": (60, 71),
        "jpi": (79, 93),
        "decay": (106, None),
    },
    "2003": {
        "mass": (18, 29),
        "dmass": (29, 38),
        "halflife": (60, 71),
        "jpi": (79, 93),
        "decay": (106, None),
    },
    "2012": {
        "mass": (18, 29),
        "dmass": (29, 38),
        "halflife": (60, 71),
        "jpi": (79, 93),
        "decay": (110, None),
    },
    "2016": {
        "mass": (18, 29),
        "dmass": (29, 38),
        "halflife": (60, 71),
        "jpi": (79, 93),
        "decay": (110, None),
    },
    "2020": {
        "mass": (18, 31),
        "dmass": (31, 42),
        "halflife": (69, 80),
        "jpi": (88, 102),
        "decay": (119, None),
    },
    "2026": {
        "mass": (18, 31),
        "dmass": (31, 42),
        "halflife": (69, 80),
        "jpi": (88, 102),
        "decay": (119, None),
    },
}

# Full column definitions (order & SQLite types)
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

# Predefined column presets for different downstream programs
COLUMN_PRESETS = {
    "full": list(COLUMN_DEFS.keys()),
    "onlineTool": ["A", "ELEMENT", "Q", "Z", "N", "ISOMERIC", "TYPE", "MASS", "HALFLIFE"],
}

# Regex for skipping mixed-state entries in older NUBASE files (mix / spmix / fsmix / admix)
MIX_PATTERN = re.compile(r"\b(?:sp|fs|ad)?mix\b", re.IGNORECASE)


def get_ion_type(electron_count: int) -> str:
    """Return charge-state label from number of remaining orbital electrons (Z - Q)."""
    if electron_count == 0:
        return "bare"
    return f"{Z_TO_ELEMENT[electron_count]}-like"


def infer_year_from_filename(filepath: str) -> str:
    """Infer NUBASE year from input filename if --year is not explicitly specified."""
    basename = os.path.basename(filepath).lower()
    for yr, patterns in [
        ("2026", ["2026", "mas26", "26"]),
        ("2020", ["2020", "mas20", "20"]),
        ("2016", ["2016", "16"]),
        ("2012", ["2012", "12"]),
        ("2003", ["2003", "03"]),
        ("1997", ["1997", "97"]),
    ]:
        if any(p in basename for p in patterns):
            return yr
    raise ValueError(
        f"Cannot infer NUBASE year from filename '{basename}'. Please specify --year explicitly."
    )


def load_binding_energy_map(csv_path: str) -> dict:
    """Load NIST binding_energy.csv into an O(1) lookup dict: {(element, Q): binding_energy_eV}."""
    df = pd.read_csv(csv_path, comment="#")
    be_map = {}
    for el, q, val in zip(df["Element"], df["Q"], df["Binding Energy"]):
        be_map[(str(el).strip(), int(q))] = float(val)
    return be_map


def parse_half_life(raw_hl: str) -> str:
    """Parse half-life string consistently across all NUBASE versions."""
    stubs = raw_hl.split()
    if not stubs:
        return "n/a"
    hl = stubs[0].rstrip("#")
    if hl and hl[-1].isdigit() and len(stubs) > 1:
        hl += " " + stubs[1]
    return hl


def build_nubase_db(
    nubase_path: str,
    binding_csv: str = "./binding_energy.csv",
    year: str = None,
    preset: str = "full",
    columns: list = None,
    output_path: str = None,
    out_dir: str = ".",
    prefix: str = "ionic_data",
    ext: str = "db",
    no_year_suffix: bool = False,
    table_name: str = "IONICDATA",
) -> str:
    t0 = time.perf_counter()

    if year is None:
        year = infer_year_from_filename(nubase_path)
    year = str(year)
    if year not in NUBASE_SCHEMAS:
        raise ValueError(f"Unsupported NUBASE year '{year}'. Supported: {sorted(NUBASE_SCHEMAS.keys())}")
    schema = NUBASE_SCHEMAS[year]

    # Resolve selected columns
    if columns:
        selected_cols = [c.strip().upper() for c in columns]
        invalid = [c for c in selected_cols if c not in COLUMN_DEFS]
        if invalid:
            raise ValueError(f"Unknown column(s): {invalid}. Valid columns: {list(COLUMN_DEFS.keys())}")
    else:
        if preset not in COLUMN_PRESETS:
            raise ValueError(f"Unknown preset '{preset}'. Available: {list(COLUMN_PRESETS.keys())}")
        selected_cols = COLUMN_PRESETS[preset]

    # Resolve output file path
    if output_path:
        db_path = output_path
    else:
        ext_clean = ext.lstrip(".")
        filename = f"{prefix}.{ext_clean}" if no_year_suffix else f"{prefix}_{year}.{ext_clean}"
        db_path = os.path.join(out_dir, filename)

    parent_dir = os.path.dirname(os.path.abspath(db_path))
    if parent_dir:
        os.makedirs(parent_dir, exist_ok=True)
    if os.path.exists(db_path):
        os.remove(db_path)

    # Load binding energy table into memory
    be_map = load_binding_energy_map(binding_csv)

    s_mass = slice(*schema["mass"])
    s_dmass = slice(*schema["dmass"])
    s_hl = slice(*schema["halflife"])
    s_jpi = slice(*schema["jpi"])
    s_decay = slice(*schema["decay"])

    rows_to_insert = []
    skipped_non_exist = 0
    skipped_mix = 0
    skipped_no_mass = 0
    skipped_no_be = 0

    with open(nubase_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.strip() or line.lstrip().startswith("#"):
                continue

            # Skip non-exist and mixed-state (spmix / fsmix / mix) rows
            if "non-exist" in line:
                skipped_non_exist += 1
                continue
            jpi_raw = line[s_jpi]
            if MIX_PATTERN.search(jpi_raw) or MIX_PATTERN.search(line[s_hl]):
                skipped_mix += 1
                continue

            A = int(line[:3])
            Z = int(line[4:7])
            isomer_state = line[7]
            element = Z_TO_ELEMENT[Z]

            mass_tokens = line[s_mass].split()
            dmass_tokens = line[s_dmass].split()
            if not mass_tokens:
                skipped_no_mass += 1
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
                skipped_no_mass += 1
                continue

            mass_acc = None
            if dmass_tokens:
                dm_str = dmass_tokens[0].rstrip("#")
                try:
                    mass_acc = float(dm_str) * KEV_TO_U
                except ValueError:
                    mass_acc = None

            half_life = parse_half_life(line[s_hl])
            jpi_base = ",".join(jpi_raw.split())
            decay_base = line[s_decay].strip()

            # Check if element has Q=0 total binding energy (except neutron Z=0)
            if Z > 0 and (element, 0) not in be_map:
                skipped_no_be += 1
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

    # Write to SQLite in one bulk transaction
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
    conn.commit()
    conn.close()

    elapsed = time.perf_counter() - t0
    print(
        f"[OK] NUBASE {year} -> {db_path} | rows={len(rows_to_insert):,} | cols={len(selected_cols)} | "
        f"skipped(non-exist={skipped_non_exist}, mix={skipped_mix}, no-mass={skipped_no_mass}, Z>103={skipped_no_be}) | "
        f"{elapsed:.2f}s"
    )
    return db_path


def main():
    parser = argparse.ArgumentParser(
        description="Generate SQLite ionic mass database from NUBASE (1997/2003/2012/2016/2020/2026)."
    )
    parser.add_argument("-i", "--input", required=True, help="Path to NUBASE ascii/txt file.")
    parser.add_argument("-b", "--binding", default="./binding_energy.csv", help="Path to NIST binding_energy.csv.")
    parser.add_argument("-y", "--year", default=None, choices=sorted(NUBASE_SCHEMAS.keys()),
                        help="NUBASE year (auto-inferred from filename if omitted).")
    parser.add_argument("-p", "--preset", default="full", choices=list(COLUMN_PRESETS.keys()),
                        help="Column preset: 'full' (14 cols) or 'onlineTool' (9 cols).")
    parser.add_argument("-c", "--columns", default=None,
                        help="Custom comma-separated column list (overrides --preset), e.g. 'A,ELEMENT,Q,MASS'.")
    parser.add_argument("-o", "--output", default=None,
                        help="Exact output file path (overrides --out-dir, --prefix, --ext, --no-year-suffix).")
    parser.add_argument("--out-dir", default=".", help="Output directory (default: current directory).")
    parser.add_argument("--prefix", default="ionic_data", help="Output filename prefix (default: ionic_data).")
    parser.add_argument("--ext", default="db", help="Output file extension, e.g. 'db' or 'sqlite' (default: db).")
    parser.add_argument("--no-year-suffix", action="store_true",
                        help="Omit '_YYYY' from output filename (e.g. ionic_data.sqlite).")

    args = parser.parse_args()
    custom_cols = args.columns.split(",") if args.columns else None

    build_nubase_db(
        nubase_path=args.input,
        binding_csv=args.binding,
        year=args.year,
        preset=args.preset,
        columns=custom_cols,
        output_path=args.output,
        out_dir=args.out_dir,
        prefix=args.prefix,
        ext=args.ext,
        no_year_suffix=args.no_year_suffix,
    )


if __name__ == "__main__":
    main()
