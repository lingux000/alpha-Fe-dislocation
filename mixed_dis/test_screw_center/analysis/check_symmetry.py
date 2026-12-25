"""
check_symmetry.py —— 螺位错测试的只读对称性诊断。

检查内容：
  1. 名义芯位到最近 Fe 柱的距离；
  2. 裸 Fe 芯的 120° 旋转（2D）与 120° 旋转 + b/3 平移（3D 三重螺旋）误差；
  3. H 候选位点集在同一三重螺旋操作下的闭合误差和位点数 mod 3；
  4. 若已有 analysis/all_results.csv，再检查三重螺旋等价位点的 Eb 差。

该脚本只读，不修改 baseline/withH/analysis 中的结果。
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "common" / "tools"))
from find_sites import read_lammps_data, read_lammps_dump, core_center


def load_reference(path):
    head = Path(path).read_text(encoding="ascii", errors="ignore")[:200]
    if head.lstrip().startswith("ITEM:"):
        return read_lammps_dump(path)
    return read_lammps_data(path)


def periodic_box(box, pz):
    return np.array([
        box["x"][1] - box["x"][0],
        box["y"][1] - box["y"][0],
        pz,
    ], dtype=float)


def nearest_column(fe, L, core):
    p = np.mod(fe, L)
    dx = p[:, 0] - core[0]
    dy = p[:, 1] - core[1]
    dx -= L[0] * np.round(dx / L[0])
    dy -= L[1] * np.round(dy / L[1])
    r = np.hypot(dx, dy)
    i = int(np.argmin(r))
    return p[i, :2], i, float(r[i])


def threefold_dist_2d(points, Lxy, center, rmax=None):
    p = np.mod(points[:, :2], Lxy)
    tree = cKDTree(p, boxsize=Lxy)
    dx = p[:, 0] - center[0]
    dy = p[:, 1] - center[1]
    c = math.cos(math.radians(120.0))
    s = math.sin(math.radians(120.0))
    q = np.empty_like(p)
    q[:, 0] = center[0] + c * dx - s * dy
    q[:, 1] = center[1] + s * dx + c * dy
    q = np.mod(q, Lxy)
    d, _ = tree.query(q)
    if rmax is not None:
        d = d[np.hypot(dx, dy) < rmax]
    return d


def threefold_dist_3d(points, L, center, shift=None, rmax=None):
    p = np.mod(points, L)
    tree = cKDTree(p, boxsize=L)
    dx = p[:, 0] - center[0]
    dy = p[:, 1] - center[1]
    c = math.cos(math.radians(120.0))
    s = math.sin(math.radians(120.0))
    q = p.copy()
    q[:, 0] = center[0] + c * dx - s * dy
    q[:, 1] = center[1] + s * dx + c * dy
    if shift is not None:
        q[:, 2] = q[:, 2] + shift
    q = np.mod(q, L)
    d, _ = tree.query(q)
    if rmax is not None:
        d = d[np.hypot(dx, dy) < rmax]
    return d


def describe(tag, d):
    print(f"{tag}: n={len(d)} mean={d.mean():.4f} p95={np.percentile(d, 95):.4f} "
          f"max={d.max():.4f} A")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--angle", default="screw_center_neg")
    ap.add_argument("--reference", help="override relaxed Fe structure (.data/.lmp)")
    ap.add_argument("--sites", help="override sites.csv")
    ap.add_argument("--results", help="override analysis/all_results.csv")
    ap.add_argument("--radius", type=float, default=12.0)
    args = ap.parse_args()

    bdir = ROOT / "baseline" / args.angle
    hdir = ROOT / "withH" / args.angle
    meta = json.loads((bdir / "case.json").read_text(encoding="utf-8"))
    pz = float(meta["pz"])
    nominal = np.array([float(meta["xdis"]), float(meta["ydis"])])

    reference = Path(args.reference) if args.reference else bdir / "relaxed0_ref.data"
    if not reference.exists():
        raise SystemExit(f"missing reference: {reference}")
    box, rows_all = load_reference(reference)
    fe = np.array([[r[2], r[3], r[4]] for r in rows_all if r[1] != 2], dtype=float)
    L = periodic_box(box, pz)
    cx, cy = core_center(meta)
    center = np.array([cx, cy])
    ci = int(np.argmin(np.hypot(fe[:, 0] - center[0], fe[:, 1] - center[1])))
    core_offset = float(np.hypot(center[0] - nominal[0], center[1] - nominal[1]))

    print(f"angle={args.angle}  pz={pz:.6f}  nominal_core=({nominal[0]:.4f},{nominal[1]:.4f})")
    print(f"core center=({center[0]:.4f},{center[1]:.4f})  offset={core_offset:.4f} A"
          + (f"  source={'DXA xc/yc' if meta.get('xc') is not None else 'nominal'}"))
    nearest_col, _, nearest_d = nearest_column(fe, L, center)
    print(f"nearest Fe column=({nearest_col[0]:.4f},{nearest_col[1]:.4f})  "
          f"auto-core-to-column={nearest_d:.4f} A")

    p = np.mod(fe, L)
    dv = p - p[ci]
    dv[:, 0] -= L[0] * np.round(dv[:, 0] / L[0])
    dv[:, 1] -= L[1] * np.round(dv[:, 1] / L[1])
    dv[:, 2] -= L[2] * np.round(dv[:, 2] / L[2])
    rr = np.linalg.norm(dv, axis=1)
    off = np.hypot(dv[:, 0], dv[:, 1]) > 0.2
    sel = (rr > 1e-3) & (rr < 2.75) & off
    uniq = np.unique(np.round(rr[sel], 3))
    print("central Fe off-axis neighbor distances <2.75 A (unique, A):",
          uniq.tolist())

    d2 = threefold_dist_2d(p, L[:2], center, rmax=args.radius)
    dplus = threefold_dist_3d(p, L, center, shift=pz / 3.0, rmax=args.radius)
    dminus = threefold_dist_3d(p, L, center, shift=-pz / 3.0, rmax=args.radius)
    shift = -pz / 3.0 if dminus.mean() < dplus.mean() else pz / 3.0
    d3 = dminus if shift < 0 else dplus
    print(f"screw shift sign: {'-pz/3' if shift < 0 else '+pz/3'}")
    describe("Fe core 2D", d2)
    describe("Fe core 3D", d3)

    sites_path = Path(args.sites) if args.sites else hdir / "sites.csv"
    if sites_path.exists():
        rows = list(csv.DictReader(open(sites_path, encoding="utf-8-sig")))
        pts = np.array([[float(r["x"]), float(r["y"]), float(r["z"])] for r in rows])
        nT = sum(1 for r in rows if r["kind"] == "T")
        nO = sum(1 for r in rows if r["kind"] == "O")
        print(f"H sites: T={nT} O={nO} total={len(rows)}  total mod 3 = {len(rows) % 3}")
        describe("H sites 2D", threefold_dist_2d(pts, L[:2], center))
        describe("H sites 3D", threefold_dist_3d(pts, L, center, shift=shift))
    else:
        print(f"H sites: missing {sites_path}")

    results_path = Path(args.results) if args.results else ROOT / "analysis" / "all_results.csv"
    if results_path.exists():
        rows = [r for r in csv.DictReader(open(results_path, encoding="utf-8-sig"))
                if r["angle"] == args.angle and r["status"] == "ok"]
        if rows:
            pts = np.array([[float(r["x_H"]), float(r["y_H"]), float(r["z_H"])]
                            for r in rows])
            eb = np.array([float(r["Eb"]) for r in rows])
            p = np.mod(pts, L)
            tree = cKDTree(p, boxsize=L)
            dx = p[:, 0] - center[0]
            dy = p[:, 1] - center[1]
            c = math.cos(math.radians(120.0))
            s = math.sin(math.radians(120.0))
            q = p.copy()
            q[:, 0] = center[0] + c * dx - s * dy
            q[:, 1] = center[1] + s * dx + c * dy
            q[:, 2] = q[:, 2] + shift
            q = np.mod(q, L)
            d, j = tree.query(q)
            mask = j != np.arange(len(rows))
            de = np.abs(eb[j] - eb)
            print(f"H Eb equivalence (3D orbits, non-self): mean={de[mask].mean():.4f} "
                  f"max={de[mask].max():.4f} eV")
            print(f"H site mapping distance: mean={d.mean():.4f} max={d.max():.4f} A")
        else:
            print("H Eb equivalence: no ok rows in all_results.csv")
    else:
        print(f"H Eb equivalence: missing {results_path}")


if __name__ == "__main__":
    main()
