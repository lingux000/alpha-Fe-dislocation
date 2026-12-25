"""
make_cases.py —— 生成 10 个角度对应的 baseline/withH 目录和输入文件。

只生成算例输入与 Cij，不生成 model.lmp，不运行 LAMMPS。
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import geometry
import rotate_cij

ROOT = Path(__file__).resolve().parents[2]
TEMPLATES = ROOT / "common" / "templates"
TOOLS = ROOT / "common" / "tools"


def render_geometry(template: str, g):
    repl = {
        "__X1__": str(g.x1), "__X2__": str(g.x2), "__X3__": str(g.x3),
        "__Y1__": str(g.y1), "__Y2__": str(g.y2), "__Y3__": str(g.y3),
        "__Z1__": str(g.z1), "__Z2__": str(g.z2), "__Z3__": str(g.z3),
        "__CIJ__": g.cij_file,
    }
    for k, v in repl.items():
        template = template.replace(k, v)
    return template


def main():
    angles = ROOT / "angles.csv"
    cases = geometry.all_geometries(angles)

    tpl_geometry = (TEMPLATES / "geometry.in.tpl").read_text(encoding="utf-8")
    tpl_build = (TEMPLATES / "build.in.tpl").read_text(encoding="utf-8")
    base_cij = rotate_cij.read_atomsk_cij(rotate_cij.BASE_CIJ)

    for g in cases:
        bdir = ROOT / "baseline" / g.id
        hdir = ROOT / "withH" / g.id
        (hdir / "chunks").mkdir(parents=True, exist_ok=True)
        (hdir / "results").mkdir(parents=True, exist_ok=True)
        bdir.mkdir(parents=True, exist_ok=True)

        (bdir / "geometry.in").write_text(render_geometry(tpl_geometry, g), encoding="ascii")
        (bdir / "build.in").write_text(tpl_build, encoding="ascii")

        for name in ("init.in", "load_model.in", "main_noH.in",
                     "make_model.in", "minimize_noH.in"):
            shutil.copyfile(TEMPLATES / name, bdir / name)

        C = rotate_cij.rotate_cij(
            base_cij,
            (g.x1, g.x2, g.x3),
            (g.y1, g.y2, g.y3),
            (g.z1, g.z2, g.z3),
        )
        rotate_cij.write_atomsk_cij(bdir / g.cij_file, C)

        meta = g.to_dict()
        meta["xc"] = None
        meta["yc"] = None
        case_path = bdir / "case.json"
        if case_path.exists():
            old = json.loads(case_path.read_text(encoding="utf-8"))
            meta["xc"] = old.get("xc")
            meta["yc"] = old.get("yc")
        case_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")

        print(f"{g.id}: baseline/withH inputs written, theta={g.theta_deg:.2f}, "
              f"box=({g.xbox:.2f},{g.ybox:.2f},{g.zbox:.2f})")

    print("done")


if __name__ == "__main__":
    main()
