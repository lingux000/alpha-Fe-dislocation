#!/usr/bin/env python3
"""Look up the isotropic lattice scale factor scale_s = a(T) / a0 from a_T.csv."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

A0 = 2.8553
DEFAULT_AT_CSV = Path(__file__).resolve().parents[1] / "lattice" / "a_T.csv"


def read_aT(csv_path: Path = DEFAULT_AT_CSV):
    csv_path = Path(csv_path)
    if not csv_path.is_file():
        raise FileNotFoundError(
            f"missing {csv_path}; run the lattice calibration and "
            "lattice/summarize_lattice.py first"
        )
    rows = []
    with csv_path.open("r", newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            rows.append({
                "T_K": float(row["T_K"]),
                "a_T_A": float(row["a_T_A"]),
                "scale_s": float(row["scale_s"]),
                "a_std_A": float(row.get("a_std_A", "nan")),
                "n_samples": int(float(row.get("n_samples", "0") or 0)),
                "temp_avg_K": float(row.get("temp_avg_K", "nan")),
                "press_avg_bar": float(row.get("press_avg_bar", "nan")),
            })
    if not rows:
        raise ValueError(f"{csv_path} contains no data rows")
    rows.sort(key=lambda r: r["T_K"])
    return rows


def get_scale(temp_K: float, csv_path: Path = DEFAULT_AT_CSV, allow_interp: bool = True) -> float:
    rows = read_aT(csv_path)
    temps = [r["T_K"] for r in rows]
    for row in rows:
        if abs(row["T_K"] - float(temp_K)) < 1e-6:
            return row["scale_s"]
    if not allow_interp:
        raise ValueError(f"temperature {temp_K} K not found in {csv_path}")
    if not (min(temps) <= float(temp_K) <= max(temps)):
        raise ValueError(
            f"temperature {temp_K} K is outside calibrated range "
            f"[{min(temps)}, {max(temps)}] K in {csv_path}"
        )
    scales = [r["scale_s"] for r in rows]
    return float(np.interp(float(temp_K), temps, scales))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--temp", type=float, required=True, help="temperature in K")
    parser.add_argument("--csv", type=Path, default=DEFAULT_AT_CSV)
    parser.add_argument("--no-interp", action="store_true")
    args = parser.parse_args(argv)
    scale = get_scale(args.temp, args.csv, allow_interp=not args.no_interp)
    print(f"{scale:.10f}")


if __name__ == "__main__":
    main()
