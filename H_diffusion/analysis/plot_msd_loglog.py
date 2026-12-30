#!/usr/bin/env python3
"""Plot multi-time-origin (lag-time) MSD on log-log axes to identify diffusive regimes.

For each run directory (runs/<angle>/T<T>/), computes lag-time MSD for:
  * total (3D)
  * z (along dislocation line)
  * xy (2D transverse plane: x + y)

and writes:
  * runs/<angle>/T<T>/analysis/msd_lag_loglog.png
      (top: log-log MSD vs lag time tau; bottom: smoothed local log-log slope alpha)
  * runs/<angle>/msd_lag_loglog_allT.png
      (all temperatures compared side-by-side for total and z)
  * runs/<angle>/msd_lag_loglog_summary.csv
      (tabulated log-log slopes alpha over candidate tau windows)

Examples:
  python analysis/plot_msd_loglog.py --angle u1_v0
  python analysis/plot_msd_loglog.py --run-dir runs/u1_v0/T600 --max-lag-frac 0.25
"""
from __future__ import annotations

import argparse
import csv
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
    DEFAULT_DT,
    DEFAULT_RUNS,
    _temp_from_dir,
    load_case_for_run,
    read_h_dump,
)

CANDIDATE_WINDOWS_PS = (
    (1.0, 5.0),
    (5.0, 20.0),
    (10.0, 60.0),
    (20.0, 80.0),
)


def load_timestep_ps(run_dir: Path, fallback_dt: float) -> float:
    case_path = run_dir / "case.json"
    if case_path.exists():
        try:
            data = json.loads(case_path.read_text(encoding="utf-8"))
            if "timestep_ps" in data:
                return float(data["timestep_ps"])
        except Exception:
            pass
    return float(fallback_dt)


def compute_lag_msd(pos: np.ndarray, dt_frame_ps: float, max_lag_frac: float):
    """Compute multi-time-origin lag-time MSD up to max_lag_frac * duration."""
    n = len(pos)
    if n < 10:
        raise ValueError(f"Trajectory too short ({n} frames)")
    max_lag = max(5, min(n - 2, int(round(n * max_lag_frac))))
    msd_xyz = np.zeros((max_lag, 3), dtype=float)
    lags = np.arange(1, max_lag + 1, dtype=float) * dt_frame_ps
    for k in range(1, max_lag + 1):
        d = pos[k:] - pos[:-k]
        msd_xyz[k - 1] = np.mean(d * d, axis=0)
    msd_xy = msd_xyz[:, 0] + msd_xyz[:, 1]
    msd_z = msd_xyz[:, 2]
    msd_total = msd_xy + msd_z
    return {
        "tau": lags,
        "total": msd_total,
        "z": msd_z,
        "xy": msd_xy,
        "x": msd_xyz[:, 0],
        "y": msd_xyz[:, 1],
        "n_frames": n,
        "duration_ps": (n - 1) * dt_frame_ps,
        "dt_frame_ps": dt_frame_ps,
    }


def loglog_slope_window(tau: np.ndarray, msd: np.ndarray, t1: float, t2: float) -> float:
    mask = (tau >= t1) & (tau <= t2) & (msd > 0)
    if np.count_nonzero(mask) < 3:
        return float("nan")
    slope, _ = np.polyfit(np.log10(tau[mask]), np.log10(msd[mask]), 1)
    return float(slope)


def local_loglog_slope(tau: np.ndarray, msd: np.ndarray, half_dec: float = 0.15):
    """Compute smoothed local log-log slope alpha(tau) on log-spaced centers."""
    pos_mask = (tau > 0) & (msd > 0)
    log_t = np.log10(tau[pos_mask])
    log_m = np.log10(msd[pos_mask])
    if len(log_t) < 5:
        return np.array([]), np.array([])
    centers = np.linspace(log_t[0] + half_dec * 0.6, log_t[-1] - half_dec * 0.6, 60)
    out_t, out_a = [], []
    for c in centers:
        w = (log_t >= c - half_dec) & (log_t <= c + half_dec)
        if np.count_nonzero(w) < 5 or np.ptp(log_t[w]) < 0.05:
            continue
        slope, _ = np.polyfit(log_t[w], log_m[w], 1)
        out_t.append(10.0 ** c)
        out_a.append(float(slope))
    return np.asarray(out_t), np.asarray(out_a)


def _add_slope_ref(ax, tau_ref_min: float, tau_ref_max: float, y_anchor: float,
                   tau_anchor: float, slope: float = 1.0, label: str = "slope = 1"):
    t_line = np.geomspace(tau_ref_min, tau_ref_max, 50)
    y_line = y_anchor * (t_line / tau_anchor) ** slope
    ax.plot(t_line, y_line, ls="--", lw=1.4, color="#555555", alpha=0.85, label=label)


def plot_single_run(line_dir_tex: str, temp_K: float, res: dict, out_path: Path):
    tau = res["tau"]
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(7.2, 6.4), sharex=True,
        gridspec_kw={"height_ratios": [2.2, 1.0]},
    )

    ax1.loglog(tau, res["total"], lw=2.2, color="#111111", label="total (3D)")
    ax1.loglog(tau, res["z"], lw=1.9, color="#1f77b4", label="z (pipe)")
    ax1.loglog(tau, res["xy"], lw=1.4, color="#ff7f0e", alpha=0.72, label="xy (x+y)")

    # Reference line slope = 1 placed cleanly in the diffusive range
    t_lo = max(tau[0] * 10.0, 5.0)
    t_hi = tau[-1] * 0.9
    if t_hi > t_lo:
        t_mid = np.sqrt(t_lo * t_hi)
        idx_mid = int(np.argmin(np.abs(tau - t_mid)))
        y_mid = float(res["total"][idx_mid]) * 1.9
        _add_slope_ref(ax1, t_lo, t_hi, y_mid, float(tau[idx_mid]), slope=1.0, label="slope = 1 (diffusive)")

    ax1.set_ylabel("Lag-time MSD (Å²)", fontsize=10.5)
    ax1.set_title(
        f"{line_dir_tex}  T={int(round(temp_K))} K  lag-time MSD (log–log, {res['duration_ps']:.0f} ps)",
        fontsize=11.5,
    )
    ax1.grid(True, which="major", ls="-", lw=0.6, alpha=0.35)
    ax1.grid(True, which="minor", ls=":", lw=0.4, alpha=0.25)
    ax1.legend(loc="upper left", frameon=True, fontsize=9.2)

    # Bottom panel: local log-log slope alpha(tau)
    for key, color, lw, alpha, label in (
        ("total", "#111111", 2.0, 0.95, "total"),
        ("z", "#1f77b4", 1.7, 0.92, "z"),
        ("xy", "#ff7f0e", 1.2, 0.65, "xy"),
    ):
        ct, ca = local_loglog_slope(tau, res[key])
        if len(ct):
            ax2.semilogx(ct, ca, lw=lw, color=color, alpha=alpha, label=label)

    ax2.axhline(1.0, ls="--", lw=1.2, color="#555555", alpha=0.85, label="α = 1")
    ax2.set_xlabel("Lag time τ (ps)", fontsize=10.5)
    ax2.set_ylabel("Local slope α", fontsize=10.5)
    ax2.set_ylim(-0.2, 2.2)
    ax2.grid(True, which="major", ls="-", lw=0.6, alpha=0.35)
    ax2.grid(True, which="minor", ls=":", lw=0.4, alpha=0.25)
    ax2.legend(loc="upper right", ncol=4, frameon=True, fontsize=8.3)

    ax2.set_xlim(tau[0], tau[-1])
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_all_temps(line_dir_tex: str, runs_data: list[tuple[float, dict]], out_path: Path):
    colors = ["#1f77b4", "#ff7f0e", "#d62728", "#2ca02c", "#9467bd"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.7), sharex=True)

    for idx, (temp_K, res) in enumerate(runs_data):
        c = colors[idx % len(colors)]
        lbl = f"T={int(round(temp_K))} K"
        ax1.loglog(res["tau"], res["total"], lw=2.0, color=c, label=lbl)
        ax2.loglog(res["tau"], res["z"], lw=2.0, color=c, label=lbl)

    # Add clean slope = 1 reference line on both panels
    tau_common = runs_data[0][1]["tau"]
    t_lo = max(tau_common[0] * 10.0, 5.0)
    t_hi = tau_common[-1] * 0.9
    if t_hi > t_lo:
        t_mid = np.sqrt(t_lo * t_hi)
        # Anchor near geometric center of all curves
        for ax, key in ((ax1, "total"), (ax2, "z")):
            vals = []
            for _, res in runs_data:
                j = int(np.argmin(np.abs(res["tau"] - t_mid)))
                if res[key][j] > 0:
                    vals.append(float(res[key][j]))
            if vals:
                y_anchor = float(np.exp(np.mean(np.log(vals))))
                _add_slope_ref(ax, t_lo, t_hi, y_anchor, float(t_mid), slope=1.0, label="slope = 1")

    ax1.set_title(f"{line_dir_tex}  total (3D) lag-time MSD", fontsize=11.5)
    ax2.set_title(f"{line_dir_tex}  z (pipe) lag-time MSD", fontsize=11.5)
    for ax in (ax1, ax2):
        ax.set_xlabel("Lag time τ (ps)", fontsize=10.5)
        ax.grid(True, which="major", ls="-", lw=0.6, alpha=0.35)
        ax.grid(True, which="minor", ls=":", lw=0.4, alpha=0.25)
        ax.legend(loc="upper left", frameon=True, fontsize=9.2)
    ax1.set_ylabel("Lag-time MSD (Å²)", fontsize=10.5)
    ax2.set_ylabel("Lag-time MSD_z (Å²)", fontsize=10.5)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def discover_run_dirs(args) -> list[Path]:
    if args.run_dir:
        return [Path(p).resolve() for p in args.run_dir]
    angle_dir = Path(args.runs_root).resolve() / args.angle
    if not angle_dir.exists():
        raise FileNotFoundError(f"Angle directory not found: {angle_dir}")
    dirs = [p for p in angle_dir.iterdir() if p.is_dir() and (p / "H_traj.dump").exists()]
    dirs.sort(key=lambda p: (_temp_from_dir(p) if _temp_from_dir(p) is not None else 1e9, p.name))
    return dirs


def main():
    ap = argparse.ArgumentParser(description="Plot log-log lag-time MSD figures.")
    ap.add_argument("--angle", default="u1_v0", help="Angle directory name under runs/")
    ap.add_argument("--runs-root", default=str(DEFAULT_RUNS), help="Root runs/ directory")
    ap.add_argument("--run-dir", nargs="*", help="Explicit run directory path(s)")
    ap.add_argument("--max-lag-frac", type=float, default=0.25,
                    help="Maximum lag time as a fraction of total trajectory duration (default: 0.25)")
    ap.add_argument("--timestep-ps", type=float, default=DEFAULT_DT,
                    help="Fallback MD timestep in ps if case.json is missing")
    args = ap.parse_args()

    run_dirs = discover_run_dirs(args)
    if not run_dirs:
        print("ERROR: no run directories containing H_traj.dump found.", file=sys.stderr)
        sys.exit(1)

    runs_data = []
    csv_rows = []
    line_dir_tex_common = args.angle
    line_dir_common = args.angle

    for run_dir in run_dirs:
        temp_K = _temp_from_dir(run_dir)
        if temp_K is None:
            temp_K = 0.0
        angle = run_dir.parent.name
        try:
            meta = load_case_for_run(run_dir, temp_K, DEFAULT_CASES, DEFAULT_AT, angle)
            line_dir = meta["line_dir"]
            line_dir_tex = meta["line_dir_tex"]
            dt_md = meta["timestep_ps"]
        except Exception:
            line_dir = angle
            line_dir_tex = angle
            dt_md = load_timestep_ps(run_dir, args.timestep_ps)
        line_dir_common = line_dir
        line_dir_tex_common = line_dir_tex

        traj = read_h_dump(run_dir / "H_traj.dump")
        time_ps = traj["step"] * dt_md
        dt_frame = float(np.median(np.diff(time_ps)))
        pos = np.column_stack([traj["x"], traj["y"], traj["z"]])

        res = compute_lag_msd(pos, dt_frame, args.max_lag_frac)
        out_png = run_dir / "analysis" / "msd_lag_loglog.png"
        plot_single_run(line_dir_tex, temp_K, res, out_png)
        runs_data.append((temp_K, res))

        row = {
            "line_dir": line_dir,
            "angle": angle,
            "temperature_K": int(round(temp_K)),
            "n_frames": res["n_frames"],
            "duration_ps": round(res["duration_ps"], 4),
            "dt_frame_ps": round(res["dt_frame_ps"], 4),
            "max_lag_ps": round(float(res["tau"][-1]), 4),
        }
        print(
            f"[{line_dir} T={int(round(temp_K))} K] "
            f"{res['n_frames']} frames, dur={res['duration_ps']:.1f} ps, "
            f"max_lag={res['tau'][-1]:.1f} ps -> {out_png}"
        )
        for t1, t2 in CANDIDATE_WINDOWS_PS:
            if t2 > float(res["tau"][-1]):
                continue
            tag = f"{int(t1)}-{int(t2)}ps"
            a_tot = loglog_slope_window(res["tau"], res["total"], t1, t2)
            a_z = loglog_slope_window(res["tau"], res["z"], t1, t2)
            a_xy = loglog_slope_window(res["tau"], res["xy"], t1, t2)
            row[f"alpha_total_{tag}"] = round(a_tot, 4)
            row[f"alpha_z_{tag}"] = round(a_z, 4)
            row[f"alpha_xy_{tag}"] = round(a_xy, 4)
            print(f"  window {tag:>7s}: alpha_total={a_tot:.3f}, alpha_z={a_z:.3f}, alpha_xy={a_xy:.3f}")
        csv_rows.append(row)

    # Save combined multi-temperature figure and CSV when analyzing an angle folder
    if not args.run_dir and len(runs_data) >= 2:
        angle_dir = Path(args.runs_root).resolve() / args.angle
        all_png = angle_dir / "msd_lag_loglog_allT.png"
        plot_all_temps(line_dir_tex_common, runs_data, all_png)
        print(f"[ALL T] -> {all_png}")

        csv_path = angle_dir / "msd_lag_loglog_summary.csv"
        fieldnames = list(csv_rows[0].keys())
        with csv_path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(csv_rows)
        print(f"[CSV]   -> {csv_path}")


if __name__ == "__main__":
    main()
