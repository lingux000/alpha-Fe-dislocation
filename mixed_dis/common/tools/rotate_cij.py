"""
rotate_cij.py —— 把基础立方弹性张量旋转到每个混合位错角度的坐标系。

用法：
    python rotate_cij.py                 # 生成所有已存在基准目录的 Cij
    python rotate_cij.py --validate      # 额外做 111-110 的旋转回归校验
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

import geometry

ROOT = Path(__file__).resolve().parents[2]
BASE_CIJ = ROOT / "common" / "elastic" / "Cij_100_010_001.txt"
VALIDATION_CSV = ROOT / "common" / "elastic" / "rotation_validation.json"
OLD_EDGE_CIJ = ROOT.parent / "Fe_dis_H" / "111-110" / "Cij_111_1-10_11-2.txt"

VOIGT = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]


def read_atomsk_cij(path):
    rows = []
    for line in open(path, encoding="utf-8", errors="ignore"):
        s = line.strip()
        if not s or s.startswith("#") or s.lower().startswith("elastic"):
            continue
        rows.append([float(x) for x in s.split()])
    arr = np.array(rows, dtype=float)
    if arr.shape != (6, 6):
        raise ValueError(f"unexpected Cij shape {arr.shape} in {path}")
    return arr


def write_atomsk_cij(path, C):
    C = 0.5 * (C + C.T)
    C[np.abs(C) < 1e-10] = 0.0
    lines = ["elastic"]
    for i in range(6):
        lines.append(" ".join(f"{C[i, j]:.12g}" for j in range(6)))
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def cij_to_tensor(C):
    T = np.zeros((3, 3, 3, 3), dtype=float)
    for I, (i, j) in enumerate(VOIGT):
        for J, (k, l) in enumerate(VOIGT):
            val = C[I, J]
            for ii, jj in ((i, j), (j, i)):
                for kk, ll in ((k, l), (l, k)):
                    T[ii, jj, kk, ll] = val
    return T


def tensor_to_cij(T):
    C = np.zeros((6, 6), dtype=float)
    for I, (i, j) in enumerate(VOIGT):
        for J, (k, l) in enumerate(VOIGT):
            C[I, J] = T[i, j, k, l]
    return C


def rotation_matrix(x, y, z):
    R = np.array([x, y, z], dtype=float)
    R = R / np.linalg.norm(R, axis=1)[:, None]
    if abs(np.linalg.det(R) - 1.0) > 1e-8:
        raise ValueError(f"axes are not right-handed: det={np.linalg.det(R)}")
    return R


def rotate_cij(C_base, x, y, z):
    R = rotation_matrix(x, y, z)
    T = cij_to_tensor(C_base)
    Tp = np.einsum("ip,jq,kr,ls,pqrs->ijkl", R, R, R, R, T)
    C = tensor_to_cij(Tp)
    return 0.5 * (C + C.T)


def validation_report():
    C_base = read_atomsk_cij(BASE_CIJ)
    # 旧 111-110：x=[111], y=[1-10], z=[11-2]
    C_old = read_atomsk_cij(OLD_EDGE_CIJ)
    C_rot = rotate_cij(C_base, (1, 1, 1), (1, -1, 0), (1, 1, -2))
    max_abs = float(np.max(np.abs(C_old - C_rot)))
    max_rel = float(max_abs / np.max(np.abs(C_old)))
    eig = np.linalg.eigvalsh(C_rot)
    report = {
        "orientation": {"x": [1, 1, 1], "y": [1, -1, 0], "z": [1, 1, -2]},
        "max_abs_diff_GPa": max_abs,
        "max_rel_diff": max_rel,
        "min_eigenvalue_GPa": float(np.min(eig)),
    }
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--validate", action="store_true")
    args = ap.parse_args()

    C_base = read_atomsk_cij(BASE_CIJ)
    cases = geometry.all_geometries(ROOT / "angles.csv")

    written = []
    for g in cases:
        C = rotate_cij(C_base, (g.x1, g.x2, g.x3), (g.y1, g.y2, g.y3), (g.z1, g.z2, g.z3))
        outdir = ROOT / "baseline" / g.id
        if outdir.is_dir():
            out = outdir / g.cij_file
            write_atomsk_cij(out, C)
            written.append(str(out))
        else:
            print(f"skip Cij write (no baseline dir): {g.id}")

    if args.validate:
        report = validation_report()
        VALIDATION_CSV.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(report, indent=2))
        if report["max_abs_diff_GPa"] > 1e-4:
            raise SystemExit("Cij rotation validation failed")

    print(f"wrote {len(written)} Cij files")


if __name__ == "__main__":
    main()
