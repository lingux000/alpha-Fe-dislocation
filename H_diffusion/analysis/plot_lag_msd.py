#!/usr/bin/env python3
"""Plot linear-axis multi-time-origin (lag-time) MSD with configurable tau_max and fit window.

Plot range: [0, tau_max]
Fit window: [fit_start, fit_end] (drawn as shaded band + dashed fit line + vertical ticks
            at tau1/tau2; completely hidden when --no-fit-line is passed).

For each run directory (runs/<angle>/T<T>/), writes:
  * analysis/msd_lag_total.png   -- pure total (3D) lag-time MSD
  * analysis/msd_lag_z_xy.png    -- z (pipe) and xy (x+y combined) lag-time MSD

When run in --angle mode with >=2 temperatures, also writes:
  * runs/<angle>/msd_lag_allT.png       -- side-by-side total & z comparison
  * runs/<angle>/lag_msd_summary.csv    -- fitted D_3D, D_z, D_xy, R^2, intercepts

Examples:
  # Default (tau_max = 80 ps, fit = [10, 60] ps):
  python analysis/plot_lag_msd.py --angle u1_v0

  # Per-temperature fit windows chosen from msd_lag_loglog.png:
  python analysis/plot_lag_msd.py --angle u1_v0 --tau-max-ps 80 \\
      --fit-window 400:15:80 --fit-window 500:8:30 --fit-window 600:5:20

  # Hide fit line and fit window shading:
  python analysis/plot_lag_msd.py --angle u1_v0 --no-fit-line
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from analyze_h_msd import (  # noqa: E402
    DEFAULT_AT,
    DEFAULT_CASES,
    DEFAULT_DT,
    DEFAULT_RUNS,
    _fit_line,
    _temp_from_dir,
    load_case_for_run,
    read_h_dump,
)
from plot_msd_loglog import compute_lag_msd, discover_run_dirs, load_timestep_ps  # noqa: E402

A2PS_TO_M2S = 1e-8


def parse_fit_windows(items: list[str]) -> dict[int, tuple[float, float]]:
    out: dict[int, tuple[float, float]] = {}
    for item in items or []:
        parts = item.split(":")
        if len(parts) != 3:
            raise ValueError(f"Invalid --fit-window '{item}'; expected TEMP:TAU1:TAU2 (e.g. 500:8:30)")
        t_key = int(round(float(parts[0])))
        t1, t2 = float(parts[1]), float(parts[2])
        if t2 <= t1:
            raise ValueError(f"Invalid --fit-window '{item}'; TAU2 must be > TAU1")
        out[t_key] = (t1, t2)
    return out


def _draw_fit_window(ax, fit_start: float, fit_end: float):
    ax.axvspan(fit_start, fit_end, color="0.86", alpha=0.55, zorder=0,
               label=f"fit window ({fit_start:g}–{fit_end:g} ps)")
    ax.axvline(fit_start, color="0.55", ls=":", lw=1.0, zorder=1)
    ax.axvline(fit_end, color="0.55", ls=":", lw=1.0, zorder=1)


def plot_lag_total(line_dir_tex: str, temp_K: float, tau: np.ndarray, msd_tot: np.ndarray,
                   fit_start: float, fit_end: float, slope: float, intercept: float,
                   r2: float, d3_m2s: float, show_fit_line: bool, out_path: Path):
    tau_plot = np.concatenate([[0.0], tau])
    tot_plot = np.concatenate([[0.0], msd_tot])

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.plot(tau_plot, tot_plot, color="#111111", lw=2.0, label="total lag-time MSD (3D)", zorder=3)
    if show_fit_line:
        _draw_fit_window(ax, fit_start, fit_end)
        if math.isfinite(slope):
            tfit = np.linspace(fit_start, fit_end, 100)
            ax.plot(tfit, slope * tfit + intercept, "r--", lw=1.7, zorder=4,
                    label=f"fit: D_3D={d3_m2s:.3e} m²/s, R²={r2:.3f}")
    ax.set_xlim(0.0, float(tau[-1]))
    ax.set_ylim(bottom=0.0)
    ax.set_xlabel("Lag time τ (ps)", fontsize=10.5)
    ax.set_ylabel("Lag-time MSD (Å²)", fontsize=10.5)
    ax.set_title(f"{line_dir_tex}  T={int(round(temp_K))} K  total lag-time MSD", fontsize=11.5)
    ax.grid(alpha=0.28)
    ax.legend(fontsize=8.8, loc="upper left", framealpha=0.92)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_lag_z_xy(line_dir_tex: str, temp_K: float, tau: np.ndarray, msd_z: np.ndarray,
                  msd_xy: np.ndarray, fit_start: float, fit_end: float,
                  sz: float, iz: float, r2z: float, dz_m2s: float,
                  show_fit_line: bool, out_path: Path):
    tau_plot = np.concatenate([[0.0], tau])
    z_plot = np.concatenate([[0.0], msd_z])
    xy_plot = np.concatenate([[0.0], msd_xy])

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.plot(tau_plot, z_plot, color="#1f77b4", lw=2.1, label="z (pipe)", zorder=3)
    ax.plot(tau_plot, xy_plot, color="#ff7f0e", lw=1.4, alpha=0.78, label="xy (x+y)", zorder=2)
    if show_fit_line:
        _draw_fit_window(ax, fit_start, fit_end)
        if math.isfinite(sz):
            tfit = np.linspace(fit_start, fit_end, 100)
            ax.plot(tfit, sz * tfit + iz, "r--", lw=1.7, zorder=4,
                    label=f"fit z: D_z={dz_m2s:.3e} m²/s, R²={r2z:.3f}")
    ax.set_xlim(0.0, float(tau[-1]))
    ax.set_ylim(bottom=0.0)
    ax.set_xlabel("Lag time τ (ps)", fontsize=10.5)
    ax.set_ylabel("Lag-time MSD (Å²)", fontsize=10.5)
    ax.set_title(f"{line_dir_tex}  T={int(round(temp_K))} K  z & xy lag-time MSD", fontsize=11.5)
    ax.grid(alpha=0.28)
    ax.legend(fontsize=8.8, loc="upper left", framealpha=0.92)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_all_temps(line_dir_tex: str, runs_data: list[dict], out_path: Path):
    colors = ["#1f77b4", "#ff7f0e", "#d62728", "#2ca02c", "#9467bd"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6), sharex=True)

    tau_max = max(float(d["tau"][-1]) for d in runs_data)
    for idx, d in enumerate(runs_data):
        c = colors[idx % len(colors)]
        lbl = f"T={int(round(d['temp_K']))} K"
        tau_plot = np.concatenate([[0.0], d["tau"]])
        ax1.plot(tau_plot, np.concatenate([[0.0], d["total"]]), lw=2.0, color=c, label=lbl)
        ax2.plot(tau_plot, np.concatenate([[0.0], d["z"]]), lw=2.0, color=c, label=lbl)

    ax1.set_title(f"{line_dir_tex}  total (3D) lag-time MSD", fontsize=11.5)
    ax2.set_title(f"{line_dir_tex}  z (pipe) lag-time MSD", fontsize=11.5)
    for ax in (ax1, ax2):
        ax.set_xlim(0.0, tau_max)
        ax.set_ylim(bottom=0.0)
        ax.set_xlabel("Lag time τ (ps)", fontsize=10.5)
        ax.grid(alpha=0.28)
        ax.legend(fontsize=9.0, loc="upper left", framealpha=0.92)
    ax1.set_ylabel("Lag-time MSD (Å²)", fontsize=10.5)
    ax2.set_ylabel("Lag-time MSD_z (Å²)", fontsize=10.5)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Plot linear-axis lag-time MSD figures.")
    ap.add_argument("--angle", default="u1_v0", help="Angle directory name under runs/")
    ap.add_argument("--runs-root", default=str(DEFAULT_RUNS), help="Root runs/ directory")
    ap.add_argument("--run-dir", nargs="*", help="Explicit run directory path(s)")
    ap.add_argument("--tau-max-ps", type=float, default=80.0,
                    help="Maximum lag time tau_max to display in ps (default: 80.0)")
    ap.add_argument("--max-lag-frac", type=float, default=None,
                    help="Optional cap on tau_max as fraction of trajectory duration (overrides --tau-max-ps if smaller)")
    ap.add_argument("--fit-start-ps", type=float, default=10.0,
                    help="Default fit window start tau1 in ps (default: 10.0)")
    ap.add_argument("--fit-end-ps", type=float, default=60.0,
                    help="Default fit window end tau2 in ps (default: 60.0)")
    ap.add_argument("--fit-window", action="append", default=[],
                    help="Per-temperature fit window TEMP:TAU1:TAU2, repeatable (e.g. --fit-window 500:8:30)")
    ap.add_argument("--no-fit-line", action="store_true",
                    help="Hide fit line and fit window shading on all figures")
    ap.add_argument("--timestep-ps", type=float, default=DEFAULT_DT,
                    help="Fallback MD timestep in ps if case.json is missing")
    args = ap.parse_args(argv)

    per_temp_windows = parse_fit_windows(args.fit_window)
    run_dirs = discover_run_dirs(args)
    if not run_dirs:
        print("ERROR: no run directories containing H_traj.dump found.", file=sys.stderr)
        return 1

    runs_data = []
    csv_rows = []
    line_dir_tex_common = args.angle

    for run_dir in run_dirs:
        temp_K = _temp_from_dir(run_dir)
        if temp_K is None:
            temp_K = 0.0
        temp_int = int(round(temp_K))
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
        line_dir_tex_common = line_dir_tex

        traj = read_h_dump(run_dir / "H_traj.dump")
        time_ps = traj["step"] * dt_md
        dt_frame = float(np.median(np.diff(time_ps)))
        dur_ps = float(time_ps[-1] - time_ps[0])
        pos = np.column_stack([traj["x"], traj["y"], traj["z"]])

        tau_max_req = args.tau_max_ps
        if args.max_lag_frac is not None:
            tau_max_req = min(tau_max_req, dur_ps * args.max_lag_frac)
        max_lag_frac = min(0.95, max(0.01, tau_max_req / dur_ps))

        res = compute_lag_msd(pos, dt_frame, max_lag_frac)
        tau = res["tau"]
        fit_start, fit_end = per_temp_windows.get(temp_int, (args.fit_start_ps, args.fit_end_ps))
        fit_end = min(fit_end, float(tau[-1]))
        mask = (tau >= fit_start) & (tau <= fit_end)
        if int(np.sum(mask)) < 3:
            raise ValueError(f"T={temp_int} K: fit window [{fit_start}, {fit_end}] ps has <3 points")

        s_tot, i_tot, r2_tot = _fit_line(tau[mask], res["total"][mask])
        s_z, i_z, r2_z = _fit_line(tau[mask], res["z"][mask])
        s_xy, i_xy, r2_xy = _fit_line(tau[mask], res["xy"][mask])

        d3_m2s = s_tot / 6.0 * A2PS_TO_M2S
        dz_m2s = s_z / 2.0 * A2PS_TO_M2S
        dxy_m2s = s_xy / 4.0 * A2PS_TO_M2S

        alpha_z = float(np.polyfit(np.log10(tau[mask]), np.log10(res["z"][mask]), 1)[0]) \
            if np.all(res["z"][mask] > 0) else float("nan")
        alpha_tot = float(np.polyfit(np.log10(tau[mask]), np.log10(res["total"][mask]), 1)[0]) \
            if np.all(res["total"][mask] > 0) else float("nan")

        out_dir = run_dir / "analysis"
        plot_lag_total(
            line_dir_tex, temp_K, tau, res["total"], fit_start, fit_end,
            s_tot, i_tot, r2_tot, d3_m2s, not args.no_fit_line,
            out_dir / "msd_lag_total.png",
        )
        plot_lag_z_xy(
            line_dir_tex, temp_K, tau, res["z"], res["xy"], fit_start, fit_end,
            s_z, i_z, r2_z, dz_m2s, not args.no_fit_line,
            out_dir / "msd_lag_z_xy.png",
        )

        print(
            f"[{line_dir} T={temp_int} K] tau_max={tau[-1]:.1f} ps, fit=[{fit_start:g},{fit_end:g}] ps | "
            f"D_3D={d3_m2s:.3e} (R2={r2_tot:.4f}) | D_z={dz_m2s:.3e} (R2={r2_z:.4f}, alpha_z={alpha_z:.3f}) | "
            f"D_xy={dxy_m2s:.3e} (R2={r2_xy:.4f})"
        )

        runs_data.append({
            "temp_K": temp_K,
            "tau": tau,
            "total": res["total"],
            "z": res["z"],
            "xy": res["xy"],
        })
        csv_rows.append({
            "line_dir": line_dir,
            "angle": angle,
            "temperature_K": temp_int,
            "duration_ps": round(dur_ps, 4),
            "tau_max_ps": round(float(tau[-1]), 4),
            "fit_start_ps": round(fit_start, 4),
            "fit_end_ps": round(fit_end, 4),
            "n_fit_points": int(np.sum(mask)),
            "D_3D_m2_per_s": f"{d3_m2s:.10g}",
            "R2_total": round(r2_tot, 6),
            "intercept_total_A2": round(i_tot, 6),
            "alpha_total": round(alpha_tot, 4),
            "D_z_m2_per_s": f"{dz_m2s:.10g}",
            "R2_z": round(r2_z, 6),
            "intercept_z_A2": round(i_z, 6),
            "alpha_z": round(alpha_z, 4),
            "D_xy_m2_per_s": f"{dxy_m2s:.10g}",
            "R2_xy": round(r2_xy, 6),
            "intercept_xy_A2": round(i_xy, 6),
        })

    if not args.run_dir and len(runs_data) >= 2:
        angle_dir = Path(args.runs_root).resolve() / args.angle
        all_png = angle_dir / "msd_lag_allT.png"
        plot_all_temps(line_dir_tex_common, runs_data, all_png)
        print(f"[ALL T] -> {all_png}")

        csv_path = angle_dir / "lag_msd_summary.csv"
        with csv_path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(csv_rows[0].keys()))
            w.writeheader()
            w.writerows(csv_rows)
        print(f"[CSV]   -> {csv_path}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
