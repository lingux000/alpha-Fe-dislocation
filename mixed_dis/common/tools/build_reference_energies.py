"""
build_reference_energies.py —— 从 Fe_base / Fe_base_H 的 Ebulk.txt、Ebulk_H.txt 得到参考能量，写入 energies.json，供结合能计算使用。
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def parse(path, key):
    text = Path(path).read_text(encoding="utf-8", errors="ignore")
    m = re.search(rf"{key}\s+(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)", text)
    if not m:
        raise SystemExit(f"cannot parse {key} from {path}")
    return float(m.group(1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT))
    args = ap.parse_args()
    root = Path(args.root).resolve()
    eb = parse(root / "reference" / "Fe_base" / "Ebulk.txt", "EBULK")
    ebh = parse(root / "reference" / "Fe_base_H" / "Ebulk_H.txt", "EBULK_H")
    out = {
        "EBULK": eb,
        "EBULK_H": ebh,
        "status": "cluster_recomputed",
        "note": "Recomputed with the cluster LAMMPS 2Aug2023-openmpi environment.",
    }
    p = root / "reference" / "energies.json"
    p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"EBULK={eb:.15g}  EBULK_H={ebh:.15g}")
    print(f"wrote {p}")


if __name__ == "__main__":
    main()
