"""
run_dxa_export.py —— 用 OVITO Python 模块对弛豫结构做 DXA，并导出与 OVITO 表格同列名的 CSV。

需要 OVITO Python 环境运行（例如 ovito-venv 的 python），普通系统 Python 不可用。
输出默认：analysis/results/dxa/<angle>_dxa.csv
"""

from __future__ import annotations

import argparse
import csv
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore", message=".*OVITO.*PyPI")

from ovito.io import import_file
from ovito.modifiers import DislocationAnalysisModifier

ROOT_DEFAULT = Path(__file__).resolve().parents[2]
FIELDS = [
    "Id", "Burgers vector", "Spatial Burgers vector", "Length", "Cluster",
    "Crystal structure", "Head vertex coordinates", "Tail vertex coordinates",
]


def format_burgers(b):
    b = np.asarray(b, dtype=float)
    if np.allclose(np.abs(b) * 2.0, np.round(np.abs(b) * 2.0)):
        n = np.round(b * 2.0).astype(int)
        return f"1/2[{n[0]} {n[1]} {n[2]}]"
    return " ".join(f"{x:.4f}" for x in b)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT_DEFAULT))
    ap.add_argument("--angle", required=True)
    ap.add_argument("--reference", default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    root = Path(args.root).resolve()
    # 与加氢弛豫模板保持一致：模板 read_data relaxed0_ref.data，DXA 也读同一份 .data
    reference = (Path(args.reference) if args.reference
                 else root / "baseline" / args.angle / "relaxed0_ref.data")
    out = (Path(args.out) if args.out
           else root / "analysis" / "results" / "dxa" / f"{args.angle}_dxa.csv")
    out.parent.mkdir(parents=True, exist_ok=True)

    pipeline = import_file(str(reference))
    # 与 OVITO GUI 的 DXA 设置一致（OVITO 3.17.2 只有 DXA 1.0）
    dxa = DislocationAnalysisModifier()
    dxa.input_crystal_structure = DislocationAnalysisModifier.Lattice.BCC
    dxa.low_ca_ratio = False
    dxa.only_selected = False
    dxa.only_perfect_dislocations = False
    dxa.output_interface_mesh = False
    dxa.trial_circuit_length = 14
    dxa.circuit_stretchability = 9
    dxa.line_smoothing_enabled = True
    dxa.line_smoothing_level = 1
    dxa.line_coarsening_enabled = True
    dxa.line_point_separation = 2.5
    dxa.defect_mesh_smoothing_level = 8
    pipeline.modifiers.append(dxa)
    data = pipeline.compute()

    rows = []
    for seg in data.dislocations.segments:
        head = seg.points[0]
        tail = seg.points[-1]
        fmt3 = lambda v: f"{v[0]:.4f} {v[1]:.4f} {v[2]:.4f}"
        rows.append({
            "Id": seg.id,
            "Burgers vector": format_burgers(seg.true_burgers_vector),
            "Spatial Burgers vector": f"{seg.spatial_burgers_vector[0]:.4f} "
                                      f"{seg.spatial_burgers_vector[1]:.4f} "
                                      f"{seg.spatial_burgers_vector[2]:.4f}",
            "Length": f"{seg.length:.4f}",
            "Cluster": seg.cluster_id,
            "Crystal structure": "BCC",
            "Head vertex coordinates": fmt3(head),
            "Tail vertex coordinates": fmt3(tail),
        })

    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    print(f"{args.angle}: {len(rows)} segments -> {out}")
    for r in rows:
        print(f"  Id={r['Id']} Burgers={r['Burgers vector']} "
              f"Length={r['Length']} Head={r['Head vertex coordinates']}")


if __name__ == "__main__":
    main()
