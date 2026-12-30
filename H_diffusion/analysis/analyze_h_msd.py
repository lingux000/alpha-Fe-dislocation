#!/usr/bin/env python3
"""Post-process single-H NVT-MSD runs.

For each run directory (runs/<angle>/T<T>/) this script:
  * parses H_traj.dump, msd_H.dat and log.lammps;
  * checks log health (Dangerous builds, neighbor builds, ERROR/WARNING/Lost atoms);
  * extracts production temperature/potential-energy statistics and linear drift;
  * computes H distance from the scaled dislocation core and detach thresholds;
  * fits MSD(t) = 6 D t and writes msd_total.png / msd_z_xy.png;
  * writes analysis_summary.json and summary.csv.

(XY trajectory plotting is decoupled into analysis/plot_h_trajectory.py.)

Examples:
  python analysis/analyze_h_msd.py --angle u1_v0
  python analysis/analyze_h_msd.py --run-dir runs/u1_v0/T400
  python analysis/analyze_h_msd.py --angle u1_v0 --no-fit-line
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

H_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(H_ROOT / "common"))
from scale_from_aT import get_scale  # noqa: E402

DEFAULT_RUNS = H_ROOT / "runs"
DEFAULT_CASES = H_ROOT / "cases"
DEFAULT_AT = H_ROOT / "lattice" / "a_T.csv"
DEFAULT_DT = 0.0005
THRESHOLDS = (10.0, 30.0, 45.0)
SUMMARY_FIELDS = [
    "angle", "temperature_K", "run_dir", "status",
    "dangerous_builds", "neighbor_builds", "has_error", "has_warning",
    "has_lost_atoms", "all_done",
    "temp_mean_K", "temp_std_K", "temp_allatoms_mean_K",
    "pe_mean_eV", "pe_std_eV", "pe_slope_eV_per_ps", "pe_drift_eV",
    "r_initial_A", "r_mean_A", "r_std_A", "r_max_A", "r_final_A",
    "exceed_10A", "exceed_30A", "exceed_45A", "warn_near_shell",
    "msd_final_A2", "msd_dump_final_A2", "msd_consistency_max_abs_diff_A2",
    "D_3D_m2_per_s", "D_3D_A2_per_ps", "D_3D_cm2_per_s",
    "D_x_m2_per_s", "D_y_m2_per_s", "D_z_m2_per_s",
    "fit_R2", "fit_start_ps", "fit_end_ps", "n_fit_points", "fit_source",
]


def _is_number(text: str) -> bool:
    try:
        float(text)
        return True
    except ValueError:
        return False


def _temp_from_dir(run_dir: Path):
    m = re.search(r"(?:^|[_-])T([0-9]+(?:\.[0-9]+)?)$", run_dir.name)
    return float(m.group(1)) if m else None


def _fit_line(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(x) < 2 or np.ptp(x) == 0:
        return float("nan"), float("nan"), float("nan")
    slope, intercept = np.polyfit(x, y, 1)
    pred = slope * x + intercept
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return float(slope), float(intercept), float(r2)


def _mean_std(arr):
    arr = np.asarray(arr, dtype=float)
    if len(arr) == 0:
        return float("nan"), float("nan")
    return float(np.mean(arr)), float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0


def _scale_about_box_center(value, lo, hi, scale):
    center = 0.5 * (float(lo) + float(hi))
    return center + float(scale) * (float(value) - center)


def format_line_direction(z1, z2, z3):
    """Return (plain_text, matplotlib_mathtext) for dislocation line [z1 z2 z3]."""
    vals = [int(round(float(v))) for v in (z1, z2, z3)]
    if all(0 <= v <= 9 for v in vals):
        plain = f"[{vals[0]}{vals[1]}{vals[2]}]"
        return plain, plain
    if all(abs(v) <= 9 for v in vals):
        plain = f"[{vals[0]} {vals[1]} {vals[2]}]"
        tex_inner = "".join(rf"\bar{{{abs(v)}}}" if v < 0 else str(v) for v in vals)
        return plain, rf"$[{tex_inner}]$"
    plain = f"[{vals[0]} {vals[1]} {vals[2]}]"
    return plain, plain


def _resolve_line_direction(base: dict, case_path: Path):
    """Extract dislocation line indices [z1 z2 z3] from case or baseline case.json."""
    sources = [base]
    rel = base.get("baseline_case_json")
    if rel:
        rel_path = Path(rel)
        for root in (H_ROOT.parent, H_ROOT, case_path.parent):
            cand = rel_path if rel_path.is_absolute() else root / rel_path
            if cand.is_file():
                try:
                    sources.append(json.loads(cand.read_text(encoding="utf-8")))
                except Exception:
                    pass
                break
    for src in sources:
        if all(k in src and src[k] is not None for k in ("z1", "z2", "z3")):
            return format_line_direction(src["z1"], src["z2"], src["z3"])
    return None, None


def read_h_dump(path: Path):
    steps, xs, ys, zs = [], [], [], []
    n_atoms_seen = []
    header = None
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        lines = fh.readlines()
    i = 0
    n = 0
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("ITEM: TIMESTEP"):
            step = int(float(lines[i + 1].strip()))
            i += 2
            continue
        if line.startswith("ITEM: NUMBER OF ATOMS"):
            n = int(lines[i + 1].strip())
            n_atoms_seen.append(n)
            i += 2
            continue
        if line.startswith("ITEM: BOX BOUNDS"):
            i += 4
            continue
        if line.startswith("ITEM: ATOMS"):
            header = line.split()[2:]
            i += 1
            rows = []
            for _ in range(n):
                parts = lines[i].split()
                i += 1
                rows.append([float(p) for p in parts])
            if not rows:
                continue
            arr = np.asarray(rows, dtype=float)
            col = {name: idx for idx, name in enumerate(header)}
            x_col = col.get("xu", col.get("x"))
            y_col = col.get("yu", col.get("y"))
            z_col = col.get("zu", col.get("z"))
            if x_col is None or y_col is None or z_col is None:
                raise ValueError(f"{path}: dump is missing x/y/z columns")
            steps.append(step)
            xs.append(float(np.mean(arr[:, x_col])))
            ys.append(float(np.mean(arr[:, y_col])))
            zs.append(float(np.mean(arr[:, z_col])))
            continue
        i += 1
    if not steps:
        raise ValueError(f"{path}: no snapshots found")
    if any(v != 1 for v in n_atoms_seen):
        print(f"WARNING: {path} contains snapshots with !=1 H atom: {sorted(set(n_atoms_seen))}",
              file=sys.stderr)
    return {
        "step": np.asarray(steps, dtype=float),
        "time": np.asarray(steps, dtype=float),
        "x": np.asarray(xs, dtype=float),
        "y": np.asarray(ys, dtype=float),
        "z": np.asarray(zs, dtype=float),
        "n_atoms": n_atoms_seen,
    }


def read_msd_file(path: Path, dt: float):
    columns = None
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                if "TimeStep" in s and "msd" in s.lower():
                    columns = s.lstrip("#").split()
                continue
            parts = s.split()
            if len(parts) >= 5 and all(_is_number(p) for p in parts[:5]):
                rows.append([float(p) for p in parts[:5]])
    if not rows:
        raise ValueError(f"{path}: no MSD rows found")
    arr = np.asarray(rows, dtype=float)
    if columns is None:
        columns = ["TimeStep", "c_msdH[1]", "c_msdH[2]", "c_msdH[3]", "c_msdH[4]"]
    columns = columns[:arr.shape[1]]

    def _find(tag, default):
        for idx, name in enumerate(columns):
            if tag in name:
                return idx
        return default

    # compute msd vector order: x, y, z, total (verified against H_traj.dump)
    idx_x = _find("[1]", 1)
    idx_y = _find("[2]", 2)
    idx_z = _find("[3]", 3)
    idx_total = _find("[4]", 4)
    return {
        "time": arr[:, 0] * dt,
        "total": arr[:, idx_total],
        "x": arr[:, idx_x],
        "y": arr[:, idx_y],
        "z": arr[:, idx_z],
        "columns": columns,
    }


def parse_thermo_blocks(text: str):
    lines = text.splitlines()
    blocks = []
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s.startswith("Step "):
            cols = s.split()
            j = i + 1
            rows = []
            while j < len(lines):
                t = lines[j].strip()
                if not t:
                    break
                parts = t.split()
                if len(parts) != len(cols):
                    break
                try:
                    vals = [float(p) for p in parts]
                except ValueError:
                    break
                rows.append(vals)
                j += 1
            if rows:
                blocks.append({"columns": cols, "data": np.asarray(rows, dtype=float)})
            i = j
        else:
            i += 1
    return blocks


def parse_log(path: Path, dt: float):
    result = {
        "present": path.is_file(),
        "dangerous_builds": None,
        "neighbor_builds": None,
        "has_error": False,
        "has_warning": False,
        "has_lost_atoms": False,
        "all_done": False,
        "error_lines": [],
        "warning_lines": [],
        "lost_atoms_lines": [],
        "production": {},
    }
    if not path.is_file():
        return result
    text = path.read_text(encoding="utf-8", errors="replace")
    dangerous = [int(m.group(1)) for m in re.finditer(r"Dangerous builds\s*=\s*([0-9]+)", text)]
    neighbor = [int(m.group(1)) for m in re.finditer(r"Neighbor list builds\s*=\s*([0-9]+)", text)]
    result["dangerous_builds"] = int(sum(dangerous)) if dangerous else 0
    result["neighbor_builds"] = int(sum(neighbor)) if neighbor else 0
    error_lines, warning_lines, lost_lines = [], [], []
    for line in text.splitlines():
        s = line.strip()
        # LAMMPS echoes the input script into the log, so only runtime lines
        # that start with ERROR/WARNING count as diagnostics.
        if re.match(r"^(?:MPI_ABORT\s*)?ERROR\b", s):
            error_lines.append(s)
        if re.match(r"^WARNING\b", s):
            warning_lines.append(s)
        if re.search(r"Lost atoms", s, re.IGNORECASE):
            lost_lines.append(s)
    result["has_error"] = bool(error_lines)
    result["has_warning"] = bool(warning_lines)
    result["has_lost_atoms"] = bool(lost_lines)
    result["all_done"] = "All done!" in text
    result["error_lines"] = error_lines[:20]
    result["warning_lines"] = list(dict.fromkeys(warning_lines))[:20]
    result["lost_atoms_lines"] = lost_lines[:20]

    blocks = [b for b in parse_thermo_blocks(text)
              if "Step" in b["columns"] and "Temp" in b["columns"]
              and ("PotEng" in b["columns"] or "E_pair" in b["columns"])]
    if not blocks:
        return result
    block = blocks[-1]
    cols = block["columns"]
    data = block["data"]
    col = {name: idx for idx, name in enumerate(cols)}
    temp_col = "c_Tfree" if "c_Tfree" in col else "Temp"
    pe_col = "PotEng" if "PotEng" in col else "E_pair"
    if "Time" in col:
        time = data[:, col["Time"]]
    else:
        time = (data[:, col["Step"]] - data[0, col["Step"]]) * dt
    temp = data[:, col[temp_col]]
    pe = data[:, col[pe_col]]
    temp_mean, temp_std = _mean_std(temp)
    pe_mean, pe_std = _mean_std(pe)
    slope, intercept, r2 = _fit_line(time, pe)
    duration = float(time[-1] - time[0]) if len(time) > 1 else 0.0
    prod = {
        "n_rows": int(len(data)),
        "time_start_ps": float(time[0]) if len(time) else None,
        "time_end_ps": float(time[-1]) if len(time) else None,
        "duration_ps": duration,
        "temp_column": temp_col,
        "temp_mean_K": temp_mean,
        "temp_std_K": temp_std,
        "pe_mean_eV": pe_mean,
        "pe_std_eV": pe_std,
        "pe_slope_eV_per_ps": slope,
        "pe_drift_eV": float(slope * duration) if math.isfinite(slope) else float("nan"),
        "pe_trend_R2": r2,
    }
    if "Temp" in col and temp_col != "Temp":
        prod["temp_allatoms_mean_K"], prod["temp_allatoms_std_K"] = _mean_std(data[:, col["Temp"]])
    result["production"] = prod
    return result


def load_case_for_run(run_dir: Path, run_temp, cases_root: Path, lattice_csv: Path, angle_hint=None):
    candidates = [run_dir / "case.json", run_dir.parent / "case.json"]
    if angle_hint:
        candidates.append(cases_root / angle_hint / "case.json")
    case_path = next((p for p in candidates if p.is_file()), None)
    if case_path is None:
        raise FileNotFoundError(
            f"no case.json found for {run_dir}; run common/prepare_case.py or pass --angle"
        )
    with case_path.open("r", encoding="utf-8") as fh:
        case = json.load(fh)

    if "runs" in case:
        base = case.get("baseline", {})
        angle = case.get("angle_id", angle_hint)
        if run_temp is None:
            run_temp = _temp_from_dir(run_dir)
        if run_temp is None:
            raise ValueError(f"cannot determine temperature for {run_dir}")
        rec = None
        for item in case["runs"]:
            if abs(float(item.get("temperature_K", "nan")) - float(run_temp)) < 1e-6:
                rec = item
                break
        if rec is None:
            raise KeyError(f"temperature {run_temp} K not in {case_path}")
        site = rec.get("site", case.get("site", {}))
        core = rec.get("core", {})
        scale = rec.get("scale_s")
    elif "temperature_K" in case:
        rec = case
        base = case.get("baseline", {})
        angle = case.get("angle_id", angle_hint)
        site = case.get("site", {})
        core = case.get("core", {})
        scale = case.get("scale_s")
        run_temp = rec.get("temperature_K", run_temp)
    else:
        rec = case
        base = case
        angle = case.get("id", angle_hint)
        site = case.get("site", {})
        core = {}
        scale = case.get("scale_s")
        if run_temp is None:
            run_temp = _temp_from_dir(run_dir)

    if run_temp is None:
        raise ValueError(f"cannot determine temperature for {run_dir}")
    temp = float(run_temp)
    if scale is None:
        scale = get_scale(temp, lattice_csv)
    scale = float(scale)

    xc = core.get("x_A", base.get("xc_A", base.get("xc")))
    yc = core.get("y_A", base.get("yc_A", base.get("yc")))
    if xc is None or yc is None:
        raise ValueError(f"case {case_path} does not contain dislocation core xc/yc")
    bounds = base.get("box_bounds_before_A")
    if bounds is None:
        box = base.get("box_A")
        if box is not None and len(box) >= 2:
            bounds = [[0.0, float(box[0])], [0.0, float(box[1])], [0.0, float(box[2])]]
    if bounds is not None and len(bounds) >= 2:
        xc_s = _scale_about_box_center(xc, bounds[0][0], bounds[0][1], scale)
        yc_s = _scale_about_box_center(yc, bounds[1][0], bounds[1][1], scale)
    else:
        xc_s = core.get("x_scaled_A", float(xc) * scale)
        yc_s = core.get("y_scaled_A", float(yc) * scale)
    dt = float(rec.get("timestep_ps", case.get("timestep_ps", DEFAULT_DT)))
    line_dir, line_dir_tex = _resolve_line_direction(base, case_path)
    if line_dir is None:
        theta_val = base.get("theta_deg", case.get("theta_deg"))
        if theta_val is not None:
            line_dir = f"θ={float(theta_val):g}°"
            line_dir_tex = line_dir
        else:
            line_dir = angle or run_dir.parent.name
            line_dir_tex = line_dir
    return {
        "angle": angle or run_dir.parent.name,
        "line_dir": line_dir,
        "line_dir_tex": line_dir_tex,
        "temperature_K": temp,
        "scale_s": scale,
        "core_x_A": float(xc),
        "core_y_A": float(yc),
        "core_x_scaled_A": float(xc_s),
        "core_y_scaled_A": float(yc_s),
        "scale_center": "box_center",
        "timestep_ps": dt,
        "site": site,
        "case_path": str(case_path),
    }


def _summary_row_from_result(result):
    qc = result["qc"]
    prod = qc.get("production", {})
    det = result["detachment"]
    diff = result["diffusion"]
    row = {
        "angle": result["angle"],
        "temperature_K": result["temperature_K"],
        "run_dir": result["run_dir"],
        "status": result["status"],
        "dangerous_builds": qc.get("dangerous_builds"),
        "neighbor_builds": qc.get("neighbor_builds"),
        "has_error": qc.get("has_error"),
        "has_warning": qc.get("has_warning"),
        "has_lost_atoms": qc.get("has_lost_atoms"),
        "all_done": qc.get("all_done"),
        "temp_mean_K": prod.get("temp_mean_K"),
        "temp_std_K": prod.get("temp_std_K"),
        "temp_allatoms_mean_K": prod.get("temp_allatoms_mean_K"),
        "pe_mean_eV": prod.get("pe_mean_eV"),
        "pe_std_eV": prod.get("pe_std_eV"),
        "pe_slope_eV_per_ps": prod.get("pe_slope_eV_per_ps"),
        "pe_drift_eV": prod.get("pe_drift_eV"),
        "r_initial_A": det.get("r_initial_A"),
        "r_mean_A": det.get("r_mean_A"),
        "r_std_A": det.get("r_std_A"),
        "r_max_A": det.get("r_max_A"),
        "r_final_A": det.get("r_final_A"),
        "exceed_10A": det.get("exceed_10A"),
        "exceed_30A": det.get("exceed_30A"),
        "exceed_45A": det.get("exceed_45A"),
        "warn_near_shell": det.get("warn_near_shell"),
        "msd_final_A2": diff.get("msd_final_A2"),
        "msd_dump_final_A2": diff.get("msd_dump_final_A2"),
        "msd_consistency_max_abs_diff_A2": diff.get("msd_consistency_max_abs_diff_A2"),
        "D_3D_m2_per_s": diff.get("D_3D_m2_per_s"),
        "D_3D_A2_per_ps": diff.get("D_3D_A2_per_ps"),
        "D_3D_cm2_per_s": diff.get("D_3D_cm2_per_s"),
        "D_x_m2_per_s": diff.get("D_x_m2_per_s"),
        "D_y_m2_per_s": diff.get("D_y_m2_per_s"),
        "D_z_m2_per_s": diff.get("D_z_m2_per_s"),
        "fit_R2": diff.get("fit_R2"),
        "fit_start_ps": diff.get("fit_start_ps"),
        "fit_end_ps": diff.get("fit_end_ps"),
        "n_fit_points": diff.get("n_fit_points"),
        "fit_source": diff.get("fit_source"),
    }
    return row


def _write_summary_csv(rows, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=SUMMARY_FIELDS, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            out = {}
            for key in SUMMARY_FIELDS:
                value = row.get(key, "")
                if isinstance(value, float):
                    out[key] = f"{value:.10g}" if math.isfinite(value) else "nan"
                else:
                    out[key] = value
            writer.writerow(out)


def analyze_run(run_dir: Path, angle_hint=None, cases_root=DEFAULT_CASES,
                lattice_csv=DEFAULT_AT, out_dir=None, fit_start=None, fit_end=None,
                make_plots=True, show_fit_line=True):
    run_dir = Path(run_dir)
    h_path = run_dir / "H_traj.dump"
    msd_path = run_dir / "msd_H.dat"
    log_path = run_dir / "log.lammps"
    if not h_path.is_file():
        raise FileNotFoundError(f"missing {h_path}")
    meta = load_case_for_run(run_dir, _temp_from_dir(run_dir), Path(cases_root),
                             Path(lattice_csv), angle_hint)
    dt = meta["timestep_ps"]
    traj = read_h_dump(h_path)
    t_dump = traj["step"] * dt
    x, y, z = traj["x"], traj["y"], traj["z"]
    dx_core = x - meta["core_x_scaled_A"]
    dy_core = y - meta["core_y_scaled_A"]
    r = np.sqrt(dx_core ** 2 + dy_core ** 2)
    detach = {
        "core_scaled_xy_A": [meta["core_x_scaled_A"], meta["core_y_scaled_A"]],
        "r_initial_A": float(r[0]),
        "r_mean_A": float(np.mean(r)),
        "r_std_A": float(np.std(r, ddof=1)) if len(r) > 1 else 0.0,
        "r_max_A": float(np.max(r)),
        "r_final_A": float(r[-1]),
        "warn_near_shell": bool(np.max(r) > 45.0),
        "thresholds": {},
        "trajectory_start_ps": float(t_dump[0]),
        "trajectory_end_ps": float(t_dump[-1]),
    }
    for th in THRESHOLDS:
        over = r > th
        key = f"{int(th)}A"
        detach["thresholds"][key] = {
            "threshold_A": th,
            "exceeded": bool(np.any(over)),
            "time_first_exceed_ps": float(t_dump[np.argmax(over)]) if np.any(over) else None,
        }
        detach[f"exceed_{int(th)}A"] = bool(np.any(over))

    msd_dump_x = (x - x[0]) ** 2
    msd_dump_y = (y - y[0]) ** 2
    msd_dump_z = (z - z[0]) ** 2
    msd_dump_total = msd_dump_x + msd_dump_y + msd_dump_z

    warnings = []
    if msd_path.is_file():
        msd = read_msd_file(msd_path, dt)
        fit_source = "msd_H.dat"
    else:
        msd = {
            "time": t_dump,
            "total": msd_dump_total,
            "x": msd_dump_x,
            "y": msd_dump_y,
            "z": msd_dump_z,
            "columns": ["from_dump"],
        }
        fit_source = "H_traj.dump"
        warnings.append("msd_H.dat missing; MSD computed from H_traj.dump")
    t_msd = msd["time"]
    total = msd["total"]
    t_end = float(np.max(t_msd)) if len(t_msd) else 0.0
    if fit_end is None:
        fit_end = 0.8 * t_end
    if fit_start is None:
        fit_start = 0.2 * t_end
    mask = (t_msd >= fit_start) & (t_msd <= fit_end)
    if int(np.sum(mask)) < 3:
        warnings.append("fit window had <3 points; using all available points")
        mask = np.ones(len(t_msd), dtype=bool)
        fit_start = float(np.min(t_msd))
        fit_end = float(np.max(t_msd))
    fit_t = t_msd[mask]
    slope, intercept, r2 = _fit_line(fit_t, total[mask])
    sx, ix, r2x = _fit_line(fit_t, msd["x"][mask])
    sy, iy, r2y = _fit_line(fit_t, msd["y"][mask])
    sz, iz, r2z = _fit_line(fit_t, msd["z"][mask])
    a2ps_to_m2s = 1e-8
    d3 = slope / 6.0
    diffusion = {
        "fit_source": fit_source,
        "fit_start_ps": float(fit_start),
        "fit_end_ps": float(fit_end),
        "n_fit_points": int(np.sum(mask)),
        "msd_final_A2": float(total[-1]),
        "msd_dump_final_A2": float(msd_dump_total[-1]),
        "msd_consistency_max_abs_diff_A2": None,
        "D_3D_A2_per_ps": float(d3),
        "D_3D_m2_per_s": float(d3 * a2ps_to_m2s),
        "D_3D_cm2_per_s": float(d3 * a2ps_to_m2s * 1e4),
        "D_x_A2_per_ps": float(sx / 2.0),
        "D_y_A2_per_ps": float(sy / 2.0),
        "D_z_A2_per_ps": float(sz / 2.0),
        "D_x_m2_per_s": float(sx / 2.0 * a2ps_to_m2s),
        "D_y_m2_per_s": float(sy / 2.0 * a2ps_to_m2s),
        "D_z_m2_per_s": float(sz / 2.0 * a2ps_to_m2s),
        "fit_R2": float(r2),
        "fit_intercept_A2": float(intercept),
        "fit_R2_components": {"x": float(r2x), "y": float(r2y), "z": float(r2z)},
    }
    if len(t_msd) and len(t_dump):
        t_upper = min(float(np.max(t_dump)), float(np.max(t_msd)))
        sel = (t_msd > 0) & (t_msd <= t_upper)
        if np.any(sel):
            dump_interp = np.interp(t_msd[sel], t_dump, msd_dump_total)
            diff_abs = np.abs(total[sel] - dump_interp)
            diffusion["msd_consistency_max_abs_diff_A2"] = float(np.max(diff_abs))

    qc = parse_log(log_path, dt)
    if not log_path.is_file():
        warnings.append("log.lammps missing")

    out_dir = Path(out_dir) if out_dir else run_dir / "analysis"
    out_dir.mkdir(parents=True, exist_ok=True)

    if make_plots:
        title_prefix = f"{meta['line_dir_tex']}  T={meta['temperature_K']:g} K"
        msd_xy = msd["x"] + msd["y"]

        # 1) Total MSD (pure total, fit window hidden when show_fit_line=False)
        fig, ax = plt.subplots(figsize=(7.2, 4.6))
        ax.plot(t_msd, total, color="#111111", lw=1.8, label="total MSD (3D)")
        if show_fit_line:
            ax.axvspan(fit_start, fit_end, color="0.85", alpha=0.5, zorder=0,
                       label=f"fit window ({fit_start:g}–{fit_end:g} ps)")
            if math.isfinite(slope):
                tfit = np.linspace(fit_start, fit_end, 100)
                ax.plot(tfit, slope * tfit + intercept, "r--", lw=1.6,
                        label=f"fit: D_3D={diffusion['D_3D_m2_per_s']:.3e} m²/s, R²={r2:.3f}")
        ax.set_xlabel("Time (ps)")
        ax.set_ylabel("MSD (Å²)")
        ax.set_title(f"{title_prefix}  total MSD")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8.5, loc="best")
        fig.tight_layout()
        fig.savefig(out_dir / "msd_total.png", dpi=180)
        plt.close(fig)

        # 2) z (pipe) and xy (x+y combined) MSD
        fig, ax = plt.subplots(figsize=(7.2, 4.6))
        ax.plot(t_msd, msd["z"], color="#1f77b4", lw=1.8, label="z (pipe)")
        ax.plot(t_msd, msd_xy, color="#ff7f0e", lw=1.2, alpha=0.72, label="xy (x+y)")
        if show_fit_line:
            ax.axvspan(fit_start, fit_end, color="0.85", alpha=0.5, zorder=0,
                       label=f"fit window ({fit_start:g}–{fit_end:g} ps)")
            if math.isfinite(sz):
                tfit = np.linspace(fit_start, fit_end, 100)
                ax.plot(tfit, sz * tfit + iz, "r--", lw=1.6,
                        label=f"fit z: D_z={diffusion['D_z_m2_per_s']:.3e} m²/s, R²={r2z:.3f}")
        ax.set_xlabel("Time (ps)")
        ax.set_ylabel("MSD (Å²)")
        ax.set_title(f"{title_prefix}  z & xy MSD")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8.5, loc="best")
        fig.tight_layout()
        fig.savefig(out_dir / "msd_z_xy.png", dpi=180)
        plt.close(fig)

    result = {
        "status": "ok",
        "run_dir": str(run_dir),
        "angle": meta["angle"],
        "temperature_K": meta["temperature_K"],
        "scale_s": meta["scale_s"],
        "timestep_ps": dt,
        "case": meta,
        "qc": qc,
        "detachment": detach,
        "diffusion": diffusion,
        "warnings": warnings,
        "analysis_dir": str(out_dir),
    }
    with (out_dir / "analysis_summary.json").open("w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, ensure_ascii=False, allow_nan=True)
        fh.write("\n")
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=None, help="single run directory")
    parser.add_argument("--runs-root", type=Path, default=DEFAULT_RUNS)
    parser.add_argument("--angle", default=None)
    parser.add_argument("--cases-root", type=Path, default=DEFAULT_CASES)
    parser.add_argument("--lattice-csv", type=Path, default=DEFAULT_AT)
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument("--fit-start-ps", type=float, default=None)
    parser.add_argument("--fit-end-ps", type=float, default=None)
    parser.add_argument("--no-fit-line", action="store_true",
                        help="hide the linear fit line and fit window shading on MSD figures "
                             "(fit and summary.csv values are still computed)")
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args(argv)

    results = []
    failures = []
    if args.run_dir:
        run_dirs = [args.run_dir]
        if args.angle is None:
            args.angle = args.run_dir.resolve().parent.name
        summary_path = (args.out_dir or args.run_dir) / "summary.csv"
    else:
        if not args.angle:
            raise SystemExit("--angle is required unless --run-dir is given")
        angle_dir = args.runs_root / args.angle
        if not angle_dir.is_dir():
            raise SystemExit(f"missing run directory: {angle_dir}")
        if (angle_dir / "H_traj.dump").is_file():
            run_dirs = [angle_dir]
        else:
            run_dirs = sorted(
                p for p in angle_dir.iterdir()
                if p.is_dir() and _temp_from_dir(p) is not None
                and ((p / "H_traj.dump").is_file() or (p / "log.lammps").is_file())
            )
        summary_path = (args.out_dir or angle_dir) / "summary.csv"

    for run_dir in run_dirs:
        try:
            res = analyze_run(
                run_dir, angle_hint=args.angle, cases_root=args.cases_root,
                lattice_csv=args.lattice_csv,
                out_dir=args.out_dir if (args.run_dir and args.out_dir) else None,
                fit_start=args.fit_start_ps, fit_end=args.fit_end_ps,
                make_plots=not args.no_plot, show_fit_line=not args.no_fit_line,
            )
            results.append(res)
            row = _summary_row_from_result(res)
            print(f"OK {res['angle']} T={res['temperature_K']} K "
                  f"D={res['diffusion']['D_3D_m2_per_s']:.3e} m^2/s "
                  f"R2={res['diffusion']['fit_R2']:.3f} "
                  f"r_max={res['detachment']['r_max_A']:.2f} A")
            if res["warnings"]:
                for w in res["warnings"]:
                    print(f"  note: {w}", file=sys.stderr)
        except Exception as exc:  # keep processing other temperatures
            failures.append((str(run_dir), str(exc)))
            print(f"FAILED {run_dir}: {exc}", file=sys.stderr)

    rows = [_summary_row_from_result(r) for r in results]
    if rows:
        _write_summary_csv(rows, summary_path)
        print(f"wrote {summary_path}")
    if failures:
        print(f"{len(failures)} run(s) failed:")
        for path, msg in failures:
            print(f"  {path}: {msg}")
        return 1
    if not rows:
        print("no runs analyzed")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
