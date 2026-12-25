"""
plot_max_vs_theta.py —— 画每个角度最大氢俘获能随角度变化的散点图。
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

ROOT = Path(__file__).resolve().parents[2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT))
    args = ap.parse_args()
    root = Path(args.root).resolve()
    rows = list(csv.DictReader(open(root / "analysis" / "results" / "summary_max.csv", encoding="utf-8-sig")))
    rows.sort(key=lambda r: float(r["theta_deg"]))
    theta = [float(r["theta_deg"]) for r in rows]
    vals = [float(r["max_Eb_eV"]) for r in rows]
    labels = [f"{float(r['theta_deg']):.1f}°" for r in rows]

    font = FontProperties(fname=r"C:\Windows\Fonts\msyh.ttc")
    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=200)
    ax.scatter(theta, vals, s=55, color="#1565C0", edgecolor="white", linewidth=0.8, zorder=3)
    ax.plot(theta, vals, color="#90A4AE", linewidth=1.0, zorder=2)
    for x, y, label in zip(theta, vals, labels):
        ax.annotate(label, (x, y), textcoords="offset points", xytext=(0, 8),
                    ha="center", fontsize=7, color="#37474F")
    ax.set_xlabel(" θ (°)", fontproperties=font)
    ax.set_ylabel("Eb_max (eV)", fontproperties=font)
    ax.set_title("Fe-bcc", fontproperties=font)
    ax.set_xlim(-90, 90)
    ax.set_xticks(range(-90, 91, 30))
    ax.grid(alpha=0.25)
    ax.axhline(0, color="#90A4AE", linewidth=0.8, linestyle="--")
    fig.tight_layout()
    out = root / "analysis" / "figures" / "eb_max_vs_theta.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print(out)


if __name__ == "__main__":
    main()
