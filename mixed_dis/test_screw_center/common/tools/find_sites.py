"""
find_sites.py —— 在 6 Å 芯区内找 T/O 间隙位（Voronoi 法）。

默认读取：
    baseline/<id>/relaxed0_ref.data
    baseline/<id>/case.json
输出：
    withH/<id>/sites.csv

芯心优先取 case.json 的 xc/yc（由 OVITO DXA 表格写入）；缺失时退回名义
xdis/ydis。也可用 --core-x/--core-y 手动覆盖。

也支持用旧的 LAMMPS dump 文件做回归测试（--reference xxx.lmp）。
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial import Voronoi

ROOT_DEFAULT = Path(__file__).resolve().parents[2]


def read_lammps_data(path):
    lines = Path(path).read_text(encoding="ascii", errors="ignore").splitlines()
    box = {}
    natoms = None
    start = None
    for idx, line in enumerate(lines):
        s = line.strip()
        if s.endswith("xlo xhi"):
            box["x"] = tuple(map(float, s.split()[:2]))
        elif s.endswith("ylo yhi"):
            box["y"] = tuple(map(float, s.split()[:2]))
        elif s.endswith("zlo zhi"):
            box["z"] = tuple(map(float, s.split()[:2]))
        elif s.lower().startswith("atoms"):
            natoms = int(lines[idx - 2].split()[0])  # reliable enough for our write_data
            start = idx + 1
            break
    if start is None:
        raise ValueError(f"Atoms section not found: {path}")
    # find the atom count directly from the header
    for line in lines[:start]:
        parts = line.split()
        if len(parts) == 2 and parts[1] == "atoms":
            natoms = int(parts[0])
            break
    rows = []
    for line in lines[start:]:
        s = line.strip()
        if not s:
            continue
        parts = s.split()
        if len(parts) < 5:
            continue
        try:
            rows.append((int(parts[0]), int(parts[1]),
                         float(parts[2]), float(parts[3]), float(parts[4])))
        except ValueError:
            break
        if natoms is not None and len(rows) >= natoms:
            break
    return box, rows


def read_lammps_dump(path):
    lines = Path(path).read_text(encoding="ascii", errors="ignore").splitlines()
    if "ATOMS" not in lines[8]:
        raise ValueError(f"unsupported dump format: {path}")
    natoms = int(lines[3].split()[0])
    box = {
        "x": tuple(map(float, lines[5].split()[:2])),
        "y": tuple(map(float, lines[6].split()[:2])),
        "z": tuple(map(float, lines[7].split()[:2])),
    }
    labels = lines[8].split()[2:]
    col = {name: i for i, name in enumerate(labels)}
    rows = []
    for line in lines[9:9 + natoms]:
        p = line.split()
        mass = float(p[col["mass"]])
        typ = int(p[col["type"]])
        if "xs" in col:
            x = box["x"][0] + float(p[col["xs"]]) * (box["x"][1] - box["x"][0])
            y = box["y"][0] + float(p[col["ys"]]) * (box["y"][1] - box["y"][0])
            z = box["z"][0] + float(p[col["zs"]]) * (box["z"][1] - box["z"][0])
        else:
            x, y, z = float(p[col["x"]]), float(p[col["y"]]), float(p[col["z"]])
        rows.append((len(rows) + 1, typ, x, y, z))
    return box, rows


def read_reference(path):
    suffix = Path(path).suffix.lower()
    if suffix == ".data":
        return read_lammps_data(path)
    return read_lammps_dump(path)


def core_center(meta):
    """位错芯心：优先使用 OVITO DXA 写入的 xc/yc，缺失时退回名义 xdis/ydis。"""
    if meta.get("xc") is not None and meta.get("yc") is not None:
        return float(meta["xc"]), float(meta["yc"])
    return float(meta["xdis"]), float(meta["ydis"])


def find_sites(reference, core_x, core_y, pz, r_find=6.0, r_cluster=16.0):
    box, rows = read_reference(reference)
    lx = box["x"][1] - box["x"][0]
    ly = box["y"][1] - box["y"][0]
    lz = box["z"][1] - box["z"][0]
    xyz = np.array([[r[2], r[3], r[4]] for r in rows], dtype=float)
    types = np.array([r[1] for r in rows], dtype=int)
    Fe = xyz[types != 2]

    r_xy = np.hypot(Fe[:, 0] - core_x, Fe[:, 1] - core_y)
    cluster = Fe[r_xy < r_cluster]
    pts = np.vstack([cluster, cluster + [0, 0, lz], cluster - [0, 0, lz]])
    vor = Voronoi(pts, qhull_options="Qbb Qc Qz")

    def nearest_fe(p):
        dx = Fe[:, 0] - p[0]
        dy = Fe[:, 1] - p[1]
        dz = Fe[:, 2] - p[2]
        dx -= lx * np.round(dx / lx)
        dy -= ly * np.round(dy / ly)
        dz -= lz * np.round(dz / lz)
        return float(np.min(np.sqrt(dx * dx + dy * dy + dz * dz)))

    def in_range(p):
        return np.hypot(p[0] - core_x, p[1] - core_y) < r_find

    T = []
    for v in vor.vertices:
        if in_range(v):
            d = nearest_fe(v)
            if 1.40 <= d <= 1.80:
                T.append((v[0], v[1], v[2] % lz, d))

    O = []
    for face, pair in zip(vor.ridge_vertices, vor.ridge_points):
        if -1 in face or len(face) != 4:
            continue
        c = vor.vertices[face].mean(axis=0)
        if not in_range(c):
            continue
        if not (2.5 <= np.linalg.norm(pts[pair[0]] - pts[pair[1]]) <= 3.2):
            continue
        d = nearest_fe(c)
        if 1.30 <= d <= 1.60:
            O.append((c[0], c[1], c[2] % lz, d))

    def dedupe(sites, tol=0.3):
        out = []
        for s in sites:
            dup = False
            for o in out:
                dx = s[0] - o[0]
                dy = s[1] - o[1]
                dz = s[2] - o[2]
                dx -= lx * round(dx / lx)
                dy -= ly * round(dy / ly)
                dz -= pz * round(dz / pz)
                if dx * dx + dy * dy + dz * dz <= tol * tol:
                    dup = True
                    break
            if not dup:
                out.append(s)
        return out

    T, O = dedupe(T), dedupe(O)
    result = []
    for kind, sites in (("T", T), ("O", O)):
        converted = []
        for x, y, z, d in sites:
            z = z % pz
            r = math.hypot(x - core_x, y - core_y)
            if r <= r_find:
                converted.append((kind, x, y, z, d, r))
        converted.sort(key=lambda t: t[5])
        result.extend(converted)
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT_DEFAULT))
    ap.add_argument("--angle", required=True, help="angle id, e.g. 07")
    ap.add_argument("--reference", help="override reference .data/.lmp")
    ap.add_argument("--pz", type=float, help="override primitive z period (Å)")
    ap.add_argument("--core-x", type=float, help="override core x (Å)")
    ap.add_argument("--core-y", type=float, help="override core y (Å)")
    ap.add_argument("--out", help="override output CSV")
    ap.add_argument("--r-find", type=float, default=6.0)
    ap.add_argument("--r-cluster", type=float, default=16.0)
    args = ap.parse_args()

    root = Path(args.root).resolve()
    bdir = root / "baseline" / args.angle
    hdir = root / "withH" / args.angle
    meta = json.loads((bdir / "case.json").read_text(encoding="utf-8"))
    reference = Path(args.reference) if args.reference else (bdir / "relaxed0_ref.data")
    pz = args.pz if args.pz is not None else float(meta["pz"])
    out = Path(args.out) if args.out else (hdir / "sites.csv")

    default_x, default_y = core_center(meta)
    if args.core_x is not None or args.core_y is not None:
        core_x = args.core_x if args.core_x is not None else default_x
        core_y = args.core_y if args.core_y is not None else default_y
    else:
        core_x, core_y = default_x, default_y
        source = "xc/yc" if meta.get("xc") is not None else "xdis/ydis"
        print(f"core center=({core_x:.4f},{core_y:.4f}) from {source}")
    sites = find_sites(reference, core_x, core_y, pz,
                       args.r_find, args.r_cluster)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["kind", "idx", "x", "y", "z", "nearest_Fe_A", "r_core_A"])
        for kind in ("T", "O"):
            rows = [s for s in sites if s[0] == kind]
            for i, (_, x, y, z, d, r) in enumerate(rows):
                w.writerow([kind, i, f"{x:.6f}", f"{y:.6f}", f"{z:.6f}",
                            f"{d:.4f}", f"{r:.4f}"])
    nT = sum(1 for s in sites if s[0] == "T")
    nO = sum(1 for s in sites if s[0] == "O")
    print(f"{args.angle}: wrote {out}  T={nT}  O={nO}  total={nT + nO}")
    print(f"reference={reference}  pz={pz:.6f}  core=({core_x:.4f},{core_y:.4f})")


if __name__ == "__main__":
    main()
