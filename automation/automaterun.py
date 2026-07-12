#!/usr/bin/env python3
"""
Automate the AE3 high-aspect-ratio wing panel codes (geowing + combo).

Sweeps chordwise / spanwise panel counts, times each solve, and records
sectional lift coefficients at the three pressure-tapped stations.

Run from anywhere:
    python automation/automaterun.py
    python automation/automaterun.py --sweep
    python automation/automaterun.py --chord 14 --span 8
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pexpect

REPO_ROOT = Path(__file__).resolve().parents[1]
RUN_DIR = REPO_ROOT / "panel_code" / "run"
RESULTS_CSV = REPO_ROOT / "results" / "resolution_study" / "output_results.csv"

# Lab wing geometry (Handout 2023/24)
WING = {
    "root_chord_m": "0.225",
    "semi_span_m": "0.6",
    "taper_ratio": "0.42",
    "le_sweep_deg": "36.9",
    "dihedral_deg": "0",
    "twist_deg": "-1.5",
    "root_incidence_deg": "0",
}


def resolve_binary(name: str) -> Path:
    """Prefer unix binaries; fall back to Windows .exe under Wine-less local use."""
    unix = RUN_DIR / name
    windows = REPO_ROOT / "panel_code" / "bin" / "windows" / f"{name}.exe"
    if unix.exists():
        return unix
    if windows.exists():
        return windows
    raise FileNotFoundError(
        f"Could not find '{name}' binary under {RUN_DIR} or panel_code/bin/windows/"
    )


def process_section_rows(section: pd.DataFrame) -> np.ndarray:
    rows = []
    for row in section.values:
        rows.append([float(x) for x in str(row[0]).split()])
    return np.asarray(rows, dtype=float)


def sectional_cl(section: pd.DataFrame) -> float:
    """Trapezoidal integration of Cp over x/c for one station file."""
    data = process_section_rows(section)
    n = len(data)
    upper = data[: n // 2 + 1]
    lower = data[n // 2 :]
    cl_upper = np.trapz(upper[:, 1], upper[:, 0])
    cl_lower = np.trapz(lower[:, 1], lower[:, 0])
    return float(cl_lower - cl_upper)


def run_geowing_and_combo(
    panels_each_side: int,
    panels_spanwise: int,
    root_incidence_deg: str | None = None,
) -> float:
    """Drive interactive geowing prompts, then run combo. Returns combo wall time [s]."""
    geowing = resolve_binary("geowing")
    combo = resolve_binary("combo")
    incidence = root_incidence_deg or WING["root_incidence_deg"]

    child = pexpect.spawn(str(geowing), cwd=str(RUN_DIR), encoding="utf-8", timeout=120)
    child.expect("DO YOU WISH TO USE A 4 DIGIT NACA AEROFOIL SECTION?")
    child.sendline("n")
    child.expect(r"DISCRETE AEROFOIL DATA FOR NASA GA\(W\)-1")
    child.expect("HOW MANY PANELS ON EACH SIDE OF THE AEROFOIL?")
    child.sendline(str(panels_each_side))
    child.expect("TRAILING EDGE BISECTOR ANGLE =")
    child.sendline(WING["root_chord_m"])
    child.expect(r"ENTER \(FLAT\) WING SEMI-SPAN \(EXCLUDING WING TIPS\)")
    child.sendline(WING["semi_span_m"])
    child.expect("ENTER TAPER RATIO")
    child.sendline(WING["taper_ratio"])
    child.expect("ENTER nccls FOR NO CENTRE CHORD LINE SWEEP")
    child.expect("OR sweep TO APPLY LEADING EDGE SWEEP")
    child.sendline("sweep")
    child.expect(r"ENTER LEADING EDGE SWEEP ANGLE \(IN DEGREES\)")
    child.sendline(WING["le_sweep_deg"])
    child.expect(r"ENTER DIHEDRAL ANGLE \(IN DEGREES\)")
    child.sendline(WING["dihedral_deg"])
    child.expect(r"ENTER TWIST ANGLE \(IN DEGREES\)")
    child.sendline(WING["twist_deg"])
    child.expect(r"ENTER ROOT INCIDENCE \(IN DEGREES\)")
    child.sendline(str(incidence))
    child.expect("HOW MANY PANELS IN THE SPANWISE DIRECTION PER SEMI-SPAN")
    child.expect(r"\(EXCLUDING WING TIPS\)\?")
    child.sendline(str(panels_spanwise))
    child.expect(pexpect.EOF)

    t0 = time.perf_counter()
    child = pexpect.spawn(str(combo), cwd=str(RUN_DIR), encoding="utf-8", timeout=600)
    child.expect(pexpect.EOF)
    return time.perf_counter() - t0


def read_sectional_cls() -> list[float]:
    cls = []
    for name in ("sect_001", "sect_002", "sect_003"):
        path = RUN_DIR / name
        section = pd.read_csv(path, header=None)
        cls.append(sectional_cl(section))
    return cls


def run_single(chord: int, span: int) -> None:
    print(f"Running geowing+combo with chordwise={chord}, spanwise={span}")
    elapsed = run_geowing_and_combo(chord, span)
    cls = read_sectional_cls()
    print(f"combo time: {elapsed:.2f} s")
    print(f"Cl sections [1,2,3]: {cls}")


def run_sweep(
    chord_values: list[int],
    span_values: list[int],
    out_csv: Path = RESULTS_CSV,
) -> Path:
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for chord in chord_values:
        for span in span_values:
            print(f"Sweep: chordwise={chord}, spanwise={span}")
            t0 = time.perf_counter()
            combo_time = run_geowing_and_combo(chord, span)
            wall = time.perf_counter() - t0
            cls = read_sectional_cls()
            rows.append([chord, span, combo_time, wall, *cls])
            print(f"  combo={combo_time:.2f}s wall={wall:.2f}s Cl={cls}")

    with out_csv.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "Panel Each Side",
                "Panel Spanwise",
                "Combo Time [s]",
                "Wall Time [s]",
                "Cl Sec1",
                "Cl Sec2",
                "Cl Sec3",
            ]
        )
        writer.writerows(rows)
    print(f"Wrote {out_csv}")
    return out_csv


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chord", type=int, default=14, help="Panels on each side of the aerofoil")
    p.add_argument("--span", type=int, default=2, help="Spanwise panels per semi-span")
    p.add_argument(
        "--sweep",
        action="store_true",
        help="Sweep chordwise 2..30 step 2 and spanwise 2..20 step 2",
    )
    p.add_argument(
        "--out",
        type=Path,
        default=RESULTS_CSV,
        help="CSV path for sweep results",
    )
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if not RUN_DIR.exists():
        print(f"Missing run directory: {RUN_DIR}", file=sys.stderr)
        return 1

    if args.sweep:
        chords = list(range(2, 31, 2))
        spans = list(range(2, 21, 2))
        run_sweep(chords, spans, args.out)
    else:
        run_single(args.chord, args.span)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
