#!/usr/bin/env python3
"""Plot H XY trajectory relative to the scaled dislocation core.

Decoupled from MSD analysis so trajectory visualization and optional Fe lattice
column projection can be toggled independently.

Examples:
  # Clean trajectory without Fe background:
  python analysis/plot_h_trajectory.py --angle u1_v0

  # With 0 K Fe atomic column projection (ideal for [111] / low-index lines):
  python analysis/plot_h_trajectory.py --angle u1_v0 --show-fe

  # Single run with custom z slice (useful for high-index mixed dislocations):
  python analysis/plot_h_trajectory.py --run-dir runs/u1_v0/T400 --show-fe --fe-z-range 0:3
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = Path(__file__).resolve().parent
H_ROOT = SCRIPT_DIR.parent
sys.path.insert(0, str(SCRIPT_DIR))

from analyze_h_msd import (  # noqa: E402
    DEFAULT_AT,
    DEFAULT_CASES,
    DEFAULT_RUNS,
    _scale_about_box_center,
    _temp_from_dir,
    load_case_for_run,
    read_h_dump,
)


def _find_data_file(meta: dict) -> Path | None:
    case_path = Path(meta["case_path"])
    try:
        raw = json.loads(case_path.read_text(encoding="utf-8"))
    except Exception:
        return None
    base = raw.get("baseline", {})
    rel = base.get("data_file")
    if not rel:
        return None
    rel_path = Path(rel)
    for root in (H_ROOT.parent, H_ROOT, case_path.parent):
        cand = rel_path if rel_path.is_absolute() else root / rel_path
        if cand.is_file():
            return cand
    return None


def read_fe_from_lammps_data(path: Path, scale: float,
                             z_range: tuple[float, float] | None = None) -> np.ndarray:
    """Read Fe atoms (type 1 and 3) from a LAMMPS data file, scaled about box_center."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    xlo = xhi = ylo = yhi = zlo = zhi = None
    in_atoms = False
    coords = []
    for line in lines:
        s = line.strip()
        if not in_atoms:
            parts = s.split()
            if len(parts) >= 4 and parts[2] == "xlo" and parts[3] == "xhi":
                xlo, xhi = float(parts[0]), float(parts[1])
            elif len(parts) >= 4 and parts[2] == "ylo" and parts[3] == "yhi":
                ylo, yhi = float(parts[0]), float(parts[1])
            elif len(parts) >= 4 and parts[2] == "zlo" and parts[3] == "zhi":
                zlo, zhi = float(parts[0]), float(parts[1])
            elif s.startswith("Atoms"):
                in_atoms = True
            continue
        if not s or s.startswith("#"):
            continue
        # Stop if next section starts
        if s[0].isalpha():
            break
        parts = s.split()
        if len(parts) < 5:
            continue
        atype = int(parts[1])
        if atype not in (1, 3):  # Fe (free=1, fixed shell=3); skip H (type=2)
            continue
        x, y, z = float(parts[2]), float(parts[3]), float(parts[4])
        if z_range is not None and not (z_range[0] <= z <= z_range[1]):
            continue
        coords.append((x, y))

    if not coords:
        return np.empty((0, 2), dtype=float)
    arr = np.asarray(coords, dtype=float)
    if xlo is not None and xhi is not None:
        cx = 0.5 * (xlo + xhi)
        arr[:, 0] = cx + scale * (arr[:, 0] - cx)
    if ylo is not None and yhi is not None:
        cy = 0.5 * (ylo + yhi)
        arr[:, 1] = cy + scale * (arr[:, 1] - cy)
    return arr


def read_fe_from_dump_frame0(path: Path,
                             z_range: tuple[float, float] | None = None) -> np.ndarray:
    """Read Fe atoms (type 1 and 3) from frame 0 of all_check.dump."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    n = 0
    while i < len(lines):
        s = lines[i].strip()
        if s.startswith("ITEM: NUMBER OF ATOMS"):
            n = int(lines[i + 1].strip())
            i += 2
            continue
        if s.startswith("ITEM: ATOMS"):
            header = s.split()[2:]
            col = {name: idx for idx, name in enumerate(header)}
            t_col = col["type"]
            x_col = col.get("xu", col.get("x"))
            y_col = col.get("yu", col.get("y"))
            z_col = col.get("zu", col.get("z"))
            coords = []
            for k in range(i + 1, i + 1 + n):
                parts = lines[k].split()
                if int(parts[t_col]) not in (1, 3):
                    continue
                z = float(parts[z_col])
                if z_range is not None and not (z_range[0] <= z <= z_range[1]):
                    continue
                coords.append((float(parts[x_col]), float(parts[y_col])))
            return np.asarray(coords, dtype=float) if coords else np.empty((0, 2), dtype=float)
        i += 1
    return np.empty((0, 2), dtype=float)


def cluster_columns_xy(pts: np.ndarray, tol: float) -> np.ndarray:
    """Average nearly overlapping (x, y) atoms belonging to the same atomic column."""
    if len(pts) == 0 or tol <= 0.0:
        return pts
    tol2 = tol * tol
    centers = []
    counts = []
    # Deterministic order for reproducible column centers
    order = np.lexsort((pts[:, 1], pts[:, 0]))
    for idx in order:
        px, py = pts[idx, 0], pts[idx, 1]
        matched = False
        for j in range(len(centers) - 1, -1, -1):
            cx, cy = centers[j]
            if px - cx > tol:
                break
            dx = px - cx
            dy = py - cy
            if dx * dx + dy * dy <= tol2:
                c = counts[j] + 1
                centers[j] = ((cx * counts[j] + px) / c, (cy * counts[j] + py) / c)
                counts[j] = c
                matched = True
                break
        if not matched:
            centers.append((px, py))
            counts.append(1)
    return np.asarray(centers, dtype=float)


def parse_z_range(text: str | None) -> tuple[float, float] | None:
    if not text:
        return None
    parts = text.split(":")
    if len(parts) != 2:
        raise ValueError(f"Invalid --fe-z-range '{text}'; expected ZMIN:ZMAX")
    zmin, zmax = float(parts[0]), float(parts[1])
    if zmax <= zmin:
        raise ValueError(f"Invalid --fe-z-range '{text}'; ZMAX must be > ZMIN")
    return zmin, zmax


def plot_trajectory_for_run(run_dir: Path, angle_hint: str | None, show_fe: bool,
                            fe_source: str, fe_cluster_tol: float,
                            fe_z_range: tuple[float, float] | None,
                            pad: float, out_name: str,
                            cases_root: Path, lattice_csv: Path) -> Path:
    meta = load_case_for_run(run_dir, _temp_from_dir(run_dir), cases_root, lattice_csv, angle_hint)
    dt = meta["timestep_ps"]
    traj = read_h_dump(run_dir / "H_traj.dump")
    t_dump = traj["step"] * dt
    dx_core = traj["x"] - meta["core_x_scaled_A"]
    dy_core = traj["y"] - meta["core_y_scaled_A"]

    xmin = min(float(np.min(dx_core)), 0.0) - pad
    xmax = max(float(np.max(dx_core)), 0.0) + pad
    ymin = min(float(np.min(dy_core)), 0.0) - pad
    ymax = max(float(np.max(dy_core)), 0.0) + pad

    fig, ax = plt.subplots(figsize=(5.6, 5.4))

    fe_count = 0
    fe_label_used = None
    if show_fe:
        fe_xy = np.empty((0, 2), dtype=float)
        data_file = _find_data_file(meta) if fe_source in ("auto", "data") else None
        dump_file = run_dir / "all_check.dump"
        if data_file is not None:
            fe_xy = read_fe_from_lammps_data(data_file, meta["scale_s"], fe_z_range)
            t_lbl = f"{int(round(meta['temperature_K']))} K"
            fe_label_used = f"Fe column ({t_lbl})" if fe_cluster_tol > 0 else f"Fe ({t_lbl})"
        elif fe_source in ("auto", "dump") and dump_file.is_file():
            fe_xy = read_fe_from_dump_frame0(dump_file, fe_z_range)
            fe_label_used = "Fe column (f0)" if fe_cluster_tol > 0 else "Fe (f0)"
        else:
            print(f"WARNING: {run_dir}: no Fe source found for --show-fe", file=sys.stderr)

        if len(fe_xy):
            fe_dx = fe_xy[:, 0] - meta["core_x_scaled_A"]
            fe_dy = fe_xy[:, 1] - meta["core_y_scaled_A"]
            in_view = (
                (fe_dx >= xmin) & (fe_dx <= xmax) &
                (fe_dy >= ymin) & (fe_dy <= ymax)
            )
            fe_vis = np.column_stack([fe_dx[in_view], fe_dy[in_view]])
            fe_vis = cluster_columns_xy(fe_vis, fe_cluster_tol)
            fe_count = len(fe_vis)
            if fe_count:
                ax.scatter(
                    fe_vis[:, 0], fe_vis[:, 1],
                    s=96, facecolors="none", edgecolors="0.62",
                    linewidths=0.9, alpha=0.72, zorder=1,
                    label=fe_label_used,
                )

    ax.plot(dx_core, dy_core, color="0.5", lw=0.4, alpha=0.45, zorder=2)
    sc = ax.scatter(dx_core, dy_core, c=t_dump, s=5, cmap="viridis", linewidths=0, zorder=3)
    ax.plot(0.0, 0.0, marker="X", color="#d62728", ms=8, mec="white", mew=0.7,
            ls="none", label="core", zorder=6)

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x – x_core (Å)")
    ax.set_ylabel("y – y_core (Å)")
    ax.set_title(f"{meta['line_dir_tex']}  T={meta['temperature_K']:g} K  H path")
    fig.colorbar(sc, ax=ax, label="time (ps)")
    ax.grid(alpha=0.22)
    ax.legend(fontsize=8.2, loc="best", framealpha=0.92, markerscale=0.8)

    out_dir = run_dir / "analysis"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / out_name
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)

    extra = f" (Fe={fe_count})" if show_fe else ""
    print(f"[{meta['line_dir']} T={meta['temperature_K']:g} K]{extra} -> {out_path}")
    return out_path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--angle", default=None, help="Angle directory name under runs/")
    ap.add_argument("--runs-root", type=Path, default=DEFAULT_RUNS)
    ap.add_argument("--run-dir", nargs="*", type=Path, default=None, help="Explicit run directory path(s)")
    ap.add_argument("--cases-root", type=Path, default=DEFAULT_CASES)
    ap.add_argument("--lattice-csv", type=Path, default=DEFAULT_AT)
    ap.add_argument("--show-fe", action="store_true",
                    help="Overlay projected Fe atomic columns in the background")
    ap.add_argument("--fe-source", choices=("auto", "data", "dump"), default="auto",
                    help="Fe coordinate source when --show-fe is set (default: auto = 0 K data, fallback dump frame 0)")
    ap.add_argument("--fe-cluster-tol", type=float, default=0.25,
                    help="XY clustering tolerance in A to merge atoms in the same column (0 disables; default: 0.25)")
    ap.add_argument("--fe-z-range", default=None,
                    help="Optional ZMIN:ZMAX slice (in unscaled/frame coordinates) to thin high-index projections")
    ap.add_argument("--pad", type=float, default=1.2,
                    help="Axis padding around H trajectory bounding box in A (default: 1.2)")
    ap.add_argument("--out-name", default="h_trajectory_xy.png",
                    help="Output filename inside each analysis/ directory (default: h_trajectory_xy.png)")
    args = ap.parse_args(argv)

    z_range = parse_z_range(args.fe_z_range)
    if args.run_dir:
        run_dirs = [p.resolve() for p in args.run_dir]
    else:
        if not args.angle:
            raise SystemExit("--angle is required unless --run-dir is given")
        angle_dir = args.runs_root.resolve() / args.angle
        if not angle_dir.is_dir():
            raise SystemExit(f"missing run directory: {angle_dir}")
        run_dirs = sorted(
            p for p in angle_dir.iterdir()
            if p.is_dir() and (p / "H_traj.dump").is_file()
        )
    if not run_dirs:
        print("ERROR: no run directories containing H_traj.dump found.", file=sys.stderr)
        return 1

    for run_dir in run_dirs:
        angle_hint = args.angle or run_dir.parent.name
        plot_trajectory_for_run(
            run_dir, angle_hint=angle_hint, show_fe=args.show_fe,
            fe_source=args.fe_source, fe_cluster_tol=args.fe_cluster_tol,
            fe_z_range=z_range, pad=args.pad, out_name=args.out_name,
            cases_root=args.cases_root, lattice_csv=args.lattice_csv,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
