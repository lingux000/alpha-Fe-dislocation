"""
plot_all_sites_eb.py —— 全部 H 位点的 Eb vs θ 分布，叠加每个角度的最大值。
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FONT = FontProperties(fname=r"C:\Windows\Fonts\msyh.ttc")
LEGEND_FONT = FontProperties(fname=r"C:\Windows\Fonts\msyh.ttc", size=8)


def main():
    all_rows = list(csv.DictReader(open(ROOT / "analysis" / "results" / "all_results.csv", encoding="utf-8-sig")))
    summary = list(csv.DictReader(open(ROOT / "analysis" / "results" / "summary_max.csv", encoding="utf-8-sig")))

    theta = np.array([float(r["theta_deg"]) for r in all_rows])
    eb = np.array([float(r["Eb"]) for r in all_rows])
    kinds = np.array([r["kind"] for r in all_rows])

    fig, ax = plt.subplots(figsize=(8.2, 5.2), dpi=200)
    for kind, color, label in (("T", "#1f77b4", "T 位"), ("O", "#d95f02", "O 位")):
        m = kinds == kind
        ax.scatter(theta[m], eb[m], s=8, alpha=0.28, color=color, label=label, rasterized=True)

    sx = [float(a["theta_deg"]) for a in summary]
    sy = [float(a["max_Eb_eV"]) for a in summary]
    ax.scatter(sx, sy, s=10, color="#111111", edgecolor="white", linewidth=0,
               zorder=5, label="每个角度最大值")
    for x, y in zip(sx, sy):
        ax.annotate(f"{x:.1f}°", (x, y), textcoords="offset points", xytext=(0, 9),
                    ha="center", fontsize=7, color="#111111")

    ax.set_xlim(-95, 95)
    ax.set_xlabel("θ (°)", fontproperties=FONT)
    ax.set_ylabel("Eb (eV)", fontproperties=FONT)
    ax.set_title("全部 H 位点的 Eb 分布", fontproperties=FONT)
    ax.grid(alpha=0.2)
    ax.axhline(0, color="#888888", lw=0.8, ls="--")
    ax.legend(loc="lower center", prop=LEGEND_FONT, markerscale=2)
    ax.set_xticks(range(-90, 91, 30))
    fig.tight_layout()
    out = ROOT / "analysis" / "figures" / "fig_all_sites_vs_theta.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(out)


if __name__ == "__main__":
    main()
