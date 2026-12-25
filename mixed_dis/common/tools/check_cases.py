"""
check_cases.py —— 检查 angles.csv 中各角度的输入、Cij、模型、无氢基线和位点结果。

用法：
    python check_cases.py                 # 检查所有角度（有哪些文件就检查哪些）
    python check_cases.py --angle 07
    python check_cases.py --stage geometry
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from pathlib import Path

import numpy as np

import geometry

try:
    import rotate_cij
except ImportError:
    rotate_cij = None

ROOT = Path(__file__).resolve().parents[2]
BASE_CIJ = ROOT / "common" / "elastic" / "Cij_100_010_001.txt"


def read_model_header(path):
    lines = Path(path).read_text(encoding="ascii", errors="ignore").splitlines()
    natoms = int(lines[2].split()[0])
    box = {}
    for line in lines:
        s = line.strip()
        if s.endswith("xlo xhi"):
            box["x"] = tuple(map(float, s.split()[:2]))
        elif s.endswith("ylo yhi"):
            box["y"] = tuple(map(float, s.split()[:2]))
        elif s.endswith("zlo zhi"):
            box["z"] = tuple(map(float, s.split()[:2]))
    return natoms, box


def read_data_atoms(path):
    lines = Path(path).read_text(encoding="ascii", errors="ignore").splitlines()
    box = {}
    natoms = None
    for idx, line in enumerate(lines):
        s = line.strip()
        if s.endswith("xlo xhi"):
            box["x"] = tuple(map(float, s.split()[:2]))
        elif s.endswith("ylo yhi"):
            box["y"] = tuple(map(float, s.split()[:2]))
        elif s.endswith("zlo zhi"):
            box["z"] = tuple(map(float, s.split()[:2]))
        elif s.lower().startswith("atoms"):
            for l in lines[:idx]:
                parts = l.split()
                if len(parts) == 2 and parts[1] == "atoms":
                    natoms = int(parts[0])
            start = idx + 1
            break
    else:
        raise ValueError("Atoms not found")
    rows = []
    for line in lines[start:]:
        p = line.split()
        if len(p) < 5:
            continue
        try:
            rows.append((int(p[1]), float(p[2]), float(p[3]), float(p[4])))
        except ValueError:
            break
        if natoms and len(rows) >= natoms:
            break
    return natoms, box, rows


def parse_energy(path, key):
    text = Path(path).read_text(encoding="utf-8", errors="ignore")
    m = re.search(rf"{key}\s+(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)", text)
    if m:
        return float(m.group(1))
    m = re.search(r"Energy initial, next-to-last, final\s*=\s*\n\s*\S+\s+\S+\s+(\S+)", text)
    return float(m.group(1)) if m else None


def check_geometry(root, aid, errors):
    bdir = root / "baseline" / aid
    meta_path = bdir / "case.json"
    if not meta_path.exists():
        errors.append(f"{aid}: missing case.json")
        return None
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    x = np.array([meta["x1"], meta["x2"], meta["x3"]], float)
    y = np.array([meta["y1"], meta["y2"], meta["y3"]], float)
    z = np.array([meta["z1"], meta["z2"], meta["z3"]], float)
    if max(abs(x @ y), abs(x @ z), abs(y @ z)) > 1e-8:
        errors.append(f"{aid}: axes not orthogonal")
    if abs(np.linalg.det(np.vstack([x, y, z]))) < 1e-8:
        errors.append(f"{aid}: axes are singular")
    bnorm = math.sqrt(meta["bx"] ** 2 + meta["by"] ** 2 + meta["bz"] ** 2)
    btarget = geometry.A0 * math.sqrt(3.0) / 2.0
    if abs(bnorm - btarget) > 1e-7:
        errors.append(f"{aid}: |b|={bnorm:.8f}, expected {btarget:.8f}")
    if not (120.0 <= meta["xbox"] <= 165.0 and 120.0 <= meta["ybox"] <= 165.0):
        errors.append(f"{aid}: x/y box unusual ({meta['xbox']:.2f},{meta['ybox']:.2f})")
    if not (12.0 <= meta["zbox"] <= 28.0):
        errors.append(f"{aid}: z box unusual ({meta['zbox']:.2f})")
    if meta["xcell"] <= 0 or meta["ycell"] <= 0 or meta["zcell"] <= 0:
        errors.append(f"{aid}: invalid cell counts")
    cij_path = bdir / meta["cij_file"]
    if not cij_path.exists():
        errors.append(f"{aid}: missing {meta['cij_file']}")
    elif rotate_cij is not None:
        C = rotate_cij.read_atomsk_cij(cij_path)
        if np.max(np.abs(C - C.T)) > 1e-8:
            errors.append(f"{aid}: Cij not symmetric")
        if np.min(np.linalg.eigvalsh(C)) <= 0:
            errors.append(f"{aid}: Cij not positive definite")
        Cbase = rotate_cij.read_atomsk_cij(BASE_CIJ)
        Cexp = rotate_cij.rotate_cij(Cbase, x, y, z)
        if np.max(np.abs(C - Cexp)) > 1e-8:
            errors.append(f"{aid}: Cij does not match rotation")
    model = bdir / "model.lmp"
    if model.exists():
        natoms, box = read_model_header(model)
        if abs(box["x"][1] - meta["xbox"]) > 0.05 or abs(box["y"][1] - meta["ybox"]) > 0.05 or abs(box["z"][1] - meta["zbox"]) > 0.05:
            errors.append(f"{aid}: model.lmp box mismatch")
    return meta


def check_baseline(root, aid, meta, errors):
    bdir = root / "baseline" / aid
    data = bdir / "relaxed0_ref.data"
    if not data.exists():
        return
    natoms, box, rows = read_data_atoms(data)
    if meta is not None:
        if abs((box["x"][1] - box["x"][0]) - meta["xbox"]) > 0.05:
            errors.append(f"{aid}: relaxed data x box mismatch")
    types = [r[0] for r in rows]
    if 2 in types:
        errors.append(f"{aid}: type 2 H present in no-H reference")
    if 3 not in types:
        errors.append(f"{aid}: no fixed shell (type 3)")
    if meta is not None:
        rad3 = [math.hypot(r[1] - meta["xdis"], r[2] - meta["ydis"]) for r in rows if r[0] == 3]
        rad1 = [math.hypot(r[1] - meta["xdis"], r[2] - meta["ydis"]) for r in rows if r[0] == 1]
        if rad3:
            if min(rad3) < 49.8 or max(rad3) > 60.2:
                errors.append(f"{aid}: shell radii [{min(rad3):.2f},{max(rad3):.2f}] outside 50-60")
        if rad1 and max(rad1) > 50.2:
            errors.append(f"{aid}: free Fe radius max {max(rad1):.2f} > 50")
    edis_path = bdir / "Edis.txt"
    if not edis_path.exists():
        errors.append(f"{aid}: missing Edis.txt")
    elif parse_energy(edis_path, "EDIS") is None:
        errors.append(f"{aid}: cannot parse EDIS")
    log = bdir / "log.lammps"
    if log.exists():
        text = log.read_text(encoding="utf-8", errors="ignore")
        for bad in ("ERROR", "Dangerous builds = 1", "Dangerous builds = 2"):
            if bad in text:
                errors.append(f"{aid}: log contains {bad!r}")


def check_sites(root, aid, errors):
    sfile = root / "withH" / aid / "sites.csv"
    if not sfile.exists():
        return
    rows = list(csv.DictReader(open(sfile, encoding="utf-8-sig")))
    if not rows:
        errors.append(f"{aid}: sites.csv is empty")
        return
    for r in rows:
        if float(r["r_core_A"]) > 6.0001:
            errors.append(f"{aid}: site beyond 6 A")
            break
    for kind, lo, hi in (("T", 1.4, 1.8), ("O", 1.3, 1.6)):
        vals = [float(r["nearest_Fe_A"]) for r in rows if r["kind"] == kind]
        if vals and (min(vals) < lo - 1e-4 or max(vals) > hi + 1e-4):
            errors.append(f"{aid}: {kind} nearest-Fe range [{min(vals):.3f},{max(vals):.3f}]")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--angle")
    ap.add_argument("--stage", choices=["all", "geometry", "baseline", "sites"], default="all")
    args = ap.parse_args()
    root = Path(args.root).resolve()
    angles = [r["id"].strip() for r in csv.DictReader(open(root / "angles.csv", encoding="utf-8-sig"))]
    if args.angle:
        angles = [args.angle]
    errors = []
    for aid in angles:
        meta = check_geometry(root, aid, errors) if args.stage in ("all", "geometry", "baseline") else None
        if args.stage in ("all", "baseline"):
            check_baseline(root, aid, meta, errors)
        if args.stage in ("all", "sites"):
            check_sites(root, aid, errors)
    if errors:
        print("FAILED")
        for e in errors:
            print(" -", e)
        raise SystemExit(1)
    print(f"OK ({len(angles)} angles, stage={args.stage})")


if __name__ == "__main__":
    main()
