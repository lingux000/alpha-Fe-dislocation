#!/usr/bin/env python3
"""Summarize lattice_T*.dat time series into a_T.csv.

The LAMMPS calibration uses a 10 x 10 x 10 conventional BCC supercell, so
a = (Lx/10 + Ly/10 + Lz/10) / 3. By default the first half of the sampled
production block is discarded and the second half is averaged.
"""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import numpy as np

A0 = 2.8553
NCELL = 10
FIELDS = ["T_K", "a_T_A", "scale_s", "a_std_A", "n_samples", "temp_avg_K", "press_avg_bar"]


def _parse_series(path: Path):
    columns = None
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                if "TimeStep" in s and "v_Lx" in s:
                    columns = s.lstrip("#").split()
                continue
            parts = s.split()
            try:
                vals = [float(p) for p in parts]
            except ValueError:
                continue
            rows.append(vals)
    if not rows:
        raise ValueError(f"no numeric samples in {path}")
    if columns is None:
        columns = ["TimeStep", "v_Lx", "v_Ly", "v_Lz", "v_Tinst", "v_Pinst"]
    ncol = min(len(columns), min(len(r) for r in rows))
    data = {columns[i]: np.array([r[i] for r in rows], dtype=float) for i in range(ncol)}
    return data


def _temperature_from_name(path: Path):
    m = re.search(r"lattice_T([0-9]+(?:\.[0-9]+)?)\.dat$", path.name)
    if not m:
        raise ValueError(f"cannot infer temperature from {path.name}")
    value = float(m.group(1))
    return int(value) if value.is_integer() else value


def summarize_file(path: Path, discard_fraction: float, ncell: int = NCELL):
    data = _parse_series(path)
    temp_k = _temperature_from_name(path)
    for key in ("v_Lx", "v_Ly", "v_Lz", "v_Tinst", "v_Pinst"):
        if key not in data:
            raise ValueError(f"{path} is missing column {key}")
    lx, ly, lz = data["v_Lx"], data["v_Ly"], data["v_Lz"]
    a_samples = (lx / ncell + ly / ncell + lz / ncell) / 3.0
    n_total = len(a_samples)
    n_discard = int(np.floor(n_total * discard_fraction))
    if n_total - n_discard < 2:
        raise ValueError(f"{path}: too few samples after discarding first {discard_fraction:.0%}")
    a_sel = a_samples[n_discard:]
    t_sel = data["v_Tinst"][n_discard:]
    p_sel = data["v_Pinst"][n_discard:]
    a_mean = float(np.mean(a_sel))
    return {
        "T_K": temp_k,
        "a_T_A": a_mean,
        "scale_s": a_mean / A0,
        "a_std_A": float(np.std(a_sel, ddof=1)) if len(a_sel) > 1 else 0.0,
        "n_samples": int(len(a_sel)),
        "temp_avg_K": float(np.mean(t_sel)),
        "press_avg_bar": float(np.mean(p_sel)),
    }, float(np.std(t_sel, ddof=1)) if len(t_sel) > 1 else 0.0


def write_aT_csv(rows, out_path: Path):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        for row in rows:
            writer.writerow({
                "T_K": f"{row['T_K']:.10g}",
                "a_T_A": f"{row['a_T_A']:.10f}",
                "scale_s": f"{row['scale_s']:.10f}",
                "a_std_A": f"{row['a_std_A']:.10f}",
                "n_samples": row["n_samples"],
                "temp_avg_K": f"{row['temp_avg_K']:.6f}",
                "press_avg_bar": f"{row['press_avg_bar']:.6f}",
            })


def main(argv=None):
    script_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs-dir", type=Path, default=script_dir / "runs",
                        help="directory containing lattice_T*.dat (searched recursively)")
    parser.add_argument("--out", type=Path, default=script_dir / "a_T.csv")
    parser.add_argument("--discard-fraction", type=float, default=0.5,
                        help="fraction of the production samples discarded at the start")
    parser.add_argument("--ncell", type=int, default=NCELL,
                        help="number of conventional cells along each box edge")
    parser.add_argument("--temperatures", default="",
                        help="optional comma-separated T filter, e.g. 400,500,600")
    args = parser.parse_args(argv)

    files = sorted(args.runs_dir.rglob("lattice_T*.dat"))
    if args.temperatures.strip():
        wanted = {float(x) for x in args.temperatures.split(",") if x.strip()}
        files = [p for p in files if float(_temperature_from_name(p)) in wanted]
    if not files:
        raise SystemExit(f"no lattice_T*.dat found under {args.runs_dir}")

    rows = []
    for path in files:
        row, t_std = summarize_file(path, args.discard_fraction, args.ncell)
        rows.append(row)
        print(f"T={row['T_K']}K a={row['a_T_A']:.6f} A scale={row['scale_s']:.6f} "
              f"a_std={row['a_std_A']:.6f} A n={row['n_samples']} "
              f"<T>={row['temp_avg_K']:.2f} K (std={t_std:.2f}) "
              f"<P>={row['press_avg_bar']:.2f} bar")

    rows.sort(key=lambda r: float(r["T_K"]))
    write_aT_csv(rows, args.out)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
