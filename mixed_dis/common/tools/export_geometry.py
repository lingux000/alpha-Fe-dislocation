"""
export_geometry.py —— 导出 10 个角度的几何/Cij dry-run 参数表。
"""

from __future__ import annotations

import csv
from pathlib import Path

import geometry

ROOT = Path(__file__).resolve().parents[2]


def main():
    cases = geometry.all_geometries(ROOT / "angles.csv")
    fields = [
        "id", "u", "v", "theta_deg",
        "x1", "x2", "x3", "y1", "y2", "y3", "z1", "z2", "z3",
        "px", "py", "pz", "xcell", "ycell", "zcell",
        "xbox", "ybox", "zbox", "xdis", "ydis",
        "bx", "by", "bz", "cij_file",
    ]
    out = ROOT / "analysis" / "geometry_table.csv"
    out.parent.mkdir(exist_ok=True)
    with open(out, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for g in cases:
            d = g.to_dict()
            w.writerow({k: d[k] for k in fields})
    print(out)


if __name__ == "__main__":
    main()
