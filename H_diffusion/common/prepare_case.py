#!/usr/bin/env python3
"""Build NVT-MSD case metadata from the static H-trapping results.

Reads:
  mixed_dis/analysis/results/summary_max.csv   (strongest H trapping site)
  mixed_dis/baseline/<angle>/case.json         (core position and geometry)
  H_diffusion/lattice/a_T.csv                  (lattice scale at each T)

Writes:
  H_diffusion/cases/<angle>/case.json
  H_diffusion/runs/<angle>/case.json
  H_diffusion/runs/<angle>/T<T>/case.json
  H_diffusion/hpc/tasklist.csv                 (angle x temperature jobs)

The same angle id can be prepared for any of the 16 angles; nothing is
hard-coded to u1_v0.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from scale_from_aT import A0, get_scale

H_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = H_ROOT.parent
DEFAULT_MIXED = REPO_ROOT / "mixed_dis"


def _parse_temperatures(text: str):
    temps = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        value = float(part)
        temps.append(int(value) if value.is_integer() else value)
    if not temps:
        raise ValueError("no temperatures given")
    return temps


def _temp_label(temp) -> str:
    return f"{int(temp)}" if float(temp).is_integer() else f"{float(temp):g}"


def _read_csv(path: Path):
    with path.open("r", newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def _load_angle_ids(mixed_root: Path, summary_rows):
    angles_csv = mixed_root / "angles.csv"
    if angles_csv.is_file():
        return [row["id"].strip() for row in _read_csv(angles_csv) if row.get("id", "").strip()]
    return [row["angle"].strip() for row in summary_rows]


def _rel_to_hroot(path: Path) -> str:
    path = path.resolve()
    try:
        return path.relative_to(H_ROOT.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _read_data_box_bounds(path: Path):
    """Return [[xlo, xhi], [ylo, yhi], [zlo, zhi]] from a LAMMPS data file."""
    found = {}
    try:
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = line.split()
                if len(parts) != 4:
                    continue
                try:
                    lo, hi = float(parts[0]), float(parts[1])
                except ValueError:
                    continue
                if parts[2] == "xlo" and parts[3] == "xhi":
                    found["x"] = [lo, hi]
                elif parts[2] == "ylo" and parts[3] == "yhi":
                    found["y"] = [lo, hi]
                elif parts[2] == "zlo" and parts[3] == "zhi":
                    found["z"] = [lo, hi]
                if len(found) == 3:
                    break
    except OSError:
        return None
    if len(found) != 3:
        return None
    return [found["x"], found["y"], found["z"]]


def _scale_about_box_center(value: float, bounds, scale: float) -> float:
    """Match LAMMPS change_box ... scale ... remap (scaling about box center)."""
    lo, hi = float(bounds[0]), float(bounds[1])
    center = 0.5 * (lo + hi)
    return center + scale * (float(value) - center)


def prepare(angle: str, temps, summary_by_angle, mixed_root: Path, a_table: Path,
            cases_dir: Path, runs_dir: Path, seed_base: int, seed_offset: int = 0):
    if angle not in summary_by_angle:
        raise KeyError(f"angle {angle} not found in summary_max.csv")
    summary = summary_by_angle[angle]
    baseline_case_path = mixed_root / "baseline" / angle / "case.json"
    if not baseline_case_path.is_file():
        raise FileNotFoundError(f"missing baseline case.json: {baseline_case_path}")
    with baseline_case_path.open("r", encoding="utf-8") as fh:
        baseline_case = json.load(fh)

    xc = float(baseline_case["xc"])
    yc = float(baseline_case["yc"])
    theta = float(baseline_case.get("theta_deg", summary.get("theta_deg", 0.0)))
    x_h = float(summary["max_x_H"])
    y_h = float(summary["max_y_H"])
    z_h = float(summary["max_z_H"])
    eb = float(summary["max_Eb_eV"])
    kind = summary["max_kind"].strip()
    idx = int(float(summary["max_idx"]))

    box_lengths = [
        float(baseline_case.get("xbox", "nan")),
        float(baseline_case.get("ybox", "nan")),
        float(baseline_case.get("zbox", "nan")),
    ]
    data_rel = f"mixed_dis/baseline/{angle}/relaxed0_ref.data"
    data_path = mixed_root / "baseline" / angle / "relaxed0_ref.data"
    box_bounds = _read_data_box_bounds(data_path)
    if box_bounds is None:
        box_bounds = [[0.0, box_lengths[0]], [0.0, box_lengths[1]], [0.0, box_lengths[2]]]

    baseline_block = {
        "a0_A": A0,
        "theta_deg": theta,
        "xc_A": xc,
        "yc_A": yc,
        "pz_A": float(baseline_case.get("pz", "nan")),
        "box_A": box_lengths,
        "box_bounds_before_A": box_bounds,
        "scale_center": "box_center",
        "data_file": data_rel,
        "potential_file": "mixed_dis/common/potential/PotentialB_Mod3_H3.fs",
        "baseline_case_json": f"mixed_dis/baseline/{angle}/case.json",
    }
    site_block = {
        "selection": "max_Eb",
        "kind": kind,
        "idx": idx,
        "Eb_eV": eb,
        "r_final_A": float(summary.get("max_r_final", "nan") or "nan"),
        "x_A": x_h,
        "y_A": y_h,
        "z_A": z_h,
    }

    run_records = []
    for i, temp in enumerate(temps):
        scale = get_scale(float(temp), a_table, allow_interp=True)
        a_t = scale * A0
        seed = int(seed_base + (seed_offset + i) * 1000 + round(float(temp)))
        label = _temp_label(temp)
        run_dir = runs_dir / angle / f"T{label}"
        run_rel = _rel_to_hroot(run_dir)
        site_for_run = dict(site_block)
        site_for_run.update({
            "x_scaled_A": _scale_about_box_center(x_h, box_bounds[0], scale),
            "y_scaled_A": _scale_about_box_center(y_h, box_bounds[1], scale),
            "z_scaled_A": _scale_about_box_center(z_h, box_bounds[2], scale),
        })
        core_for_run = {
            "x_A": xc,
            "y_A": yc,
            "x_scaled_A": _scale_about_box_center(xc, box_bounds[0], scale),
            "y_scaled_A": _scale_about_box_center(yc, box_bounds[1], scale),
        }
        record = {
            "schema": 1,
            "angle_id": angle,
            "theta_deg": theta,
            "temperature_K": temp,
            "seed": seed,
            "a0_A": A0,
            "a_T_A": a_t,
            "scale_s": scale,
            "scale_convention": "box_center",
            "timestep_ps": 0.0005,
            "core": core_for_run,
            "site": site_for_run,
            "baseline": baseline_block,
            "simulation": {
                "equil_steps": 40000,
                "prod_steps": 800000,
                "h_dump_every": 200,
                "all_dump_every": 40000,
                "dt_ps": 0.0005,
                "tdamp_ps": 0.05,
            },
            "inputs": {
                "summary_max_csv": "mixed_dis/analysis/results/summary_max.csv",
                "baseline_case_json": f"mixed_dis/baseline/{angle}/case.json",
                "a_T_csv": _rel_to_hroot(a_table),
            },
        }
        run_records.append(record)
        run_dir.mkdir(parents=True, exist_ok=True)
        with (run_dir / "case.json").open("w", encoding="utf-8") as fh:
            json.dump(record, fh, indent=2, ensure_ascii=False)
            fh.write("\n")

    angle_case = {
        "schema": 1,
        "angle_id": angle,
        "theta_deg": theta,
        "baseline": baseline_block,
        "site": site_block,
        "temperatures_K": temps,
        "runs": run_records,
    }
    angle_case_dir = cases_dir / angle
    angle_case_dir.mkdir(parents=True, exist_ok=True)
    with (angle_case_dir / "case.json").open("w", encoding="utf-8") as fh:
        json.dump(angle_case, fh, indent=2, ensure_ascii=False)
        fh.write("\n")
    angle_run_dir = runs_dir / angle
    angle_run_dir.mkdir(parents=True, exist_ok=True)
    with (angle_run_dir / "case.json").open("w", encoding="utf-8") as fh:
        json.dump(angle_case, fh, indent=2, ensure_ascii=False)
        fh.write("\n")
    return run_records


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angle", default=None, help="single angle id, e.g. u1_v0")
    parser.add_argument("--angles", default=None, help="comma-separated angle ids")
    parser.add_argument("--all", action="store_true", help="all angles from mixed_dis/angles.csv")
    parser.add_argument("--temperatures", default="400,500,600",
                        help="comma-separated temperatures in K")
    parser.add_argument("--mixed-root", type=Path, default=DEFAULT_MIXED)
    parser.add_argument("--a-table", type=Path, default=H_ROOT / "lattice" / "a_T.csv")
    parser.add_argument("--cases-dir", type=Path, default=H_ROOT / "cases")
    parser.add_argument("--runs-dir", type=Path, default=H_ROOT / "runs")
    parser.add_argument("--tasklist", type=Path, default=H_ROOT / "hpc" / "tasklist.csv")
    parser.add_argument("--seed-base", type=int, default=200000)
    parser.add_argument("--no-tasklist", action="store_true")
    args = parser.parse_args(argv)

    mixed_root = args.mixed_root.resolve()
    summary_path = mixed_root / "analysis" / "results" / "summary_max.csv"
    summary_rows = _read_csv(summary_path)
    summary_by_angle = {row["angle"].strip(): row for row in summary_rows}

    if args.all:
        angles = _load_angle_ids(mixed_root, summary_rows)
    elif args.angles:
        angles = [a.strip() for a in args.angles.split(",") if a.strip()]
    elif args.angle:
        angles = [args.angle.strip()]
    else:
        angles = ["u1_v0"]
    temps = _parse_temperatures(args.temperatures)

    all_records = []
    for angle_index, angle in enumerate(angles):
        records = prepare(angle, temps, summary_by_angle, mixed_root, args.a_table,
                          args.cases_dir, args.runs_dir, args.seed_base,
                          seed_offset=angle_index * len(temps))
        all_records.extend(records)
        for rec in records:
            print(f"prepared {angle} T={rec['temperature_K']} K "
                  f"scale={rec['scale_s']:.6f} "
                  f"site={rec['site']['kind']}{rec['site']['idx']} "
                  f"Eb={rec['site']['Eb_eV']:.8f} eV "
                  f"-> {rec['site']['x_scaled_A']:.4f},"
                  f"{rec['site']['y_scaled_A']:.4f},"
                  f"{rec['site']['z_scaled_A']:.4f} A")

    if not args.no_tasklist:
        args.tasklist.parent.mkdir(parents=True, exist_ok=True)
        with args.tasklist.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["task_id", "angle", "temperature_K", "seed", "scale",
                             "x_H", "y_H", "z_H", "run_dir"])
            for task_id, rec in enumerate(all_records):
                run_dir = Path(_rel_to_hroot(args.runs_dir.resolve() / rec["angle_id"]
                                             / f"T{_temp_label(rec['temperature_K'])}"))
                writer.writerow([
                    task_id,
                    rec["angle_id"],
                    rec["temperature_K"],
                    rec["seed"],
                    f"{rec['scale_s']:.10f}",
                    f"{rec['site']['x_A']:.10g}",
                    f"{rec['site']['y_A']:.10g}",
                    f"{rec['site']['z_A']:.10g}",
                    run_dir.as_posix(),
                ])
        print(f"wrote {args.tasklist} ({len(all_records)} tasks)")


if __name__ == "__main__":
    main()
