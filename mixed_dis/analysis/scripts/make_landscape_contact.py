"""
make_landscape_contact.py —— 将 16 个角度的 all-z 芯区 map 拼成 16:9 PPT 画幅。

版面：6 列 × 3 行；前 16 格按 θ 从小到大放角度图，右下角只保留一条收窄的 shared colorbar。
每个面板标题为“角度 + 约化晶向 [u v w]”，晶向取
analysis/reference/slip_plane_16_reduced_vectors.csv 中的 red_x,red_y,red_z。
输出：analysis/figures/landscape_16angles_ppt.png（13.333 × 7.5 in，300 dpi）
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colorbar, colors, cm

ROOT = Path(__file__).resolve().parents[2]
# 单图数据点颜色仍按原来的 -0.6 .. 0.6 eV 绝对映射，不做重标定。
VMIN, VMAX = -0.60, 0.60
# 只裁切色条的显示范围：红色（0 .. 0.45）比蓝色（-0.20 .. 0）更长。
CBAR_VMIN, CBAR_VMAX = -0.20, 0.45
CBAR_TICKS = [-0.20, 0.0, 0.20, 0.40]


def load_reduced_directions():
    path = ROOT / "analysis" / "reference" / "slip_plane_16_reduced_vectors.csv"
    directions = {}
    with open(path, newline="", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            directions[r["id"]] = (int(r["red_x"]), int(r["red_y"]), int(r["red_z"]))
    return directions


def main():
    angles = list(csv.DictReader(open(ROOT / "angles.csv", encoding="utf-8-sig")))
    angles.sort(key=lambda r: float(r["theta_deg"]))
    if len(angles) != 16:
        raise SystemExit(f"expected 16 angles, got {len(angles)}")
    directions = load_reduced_directions()
    missing = [a["id"] for a in angles if a["id"] not in directions]
    if missing:
        raise SystemExit(f"missing reduced vectors for: {', '.join(missing)}")

    # Crop the circular-map part from the 1740x1575 all-z landscape images.
    # The axes rectangle in plot_eb_landscape_mixed.py is [0.02, 0.04, 0.79, 0.83].
    crop = (34, 204, 1411, 1513)

    fig = plt.figure(figsize=(13.333, 7.5), dpi=300, facecolor="white")
    gs = fig.add_gridspec(3, 6, left=0.008, right=0.992, top=0.970, bottom=0.015,
                          wspace=0.05, hspace=0.17)

    for i, a in enumerate(angles):
        aid = a["id"]
        theta = float(a["theta_deg"])
        img = Image.open(ROOT / "analysis" / "figures" / "landscapes" / f"eb_landscape_{aid}_allz.png")
        img = img.crop(crop)
        ax = fig.add_subplot(gs[i // 6, i % 6])
        ax.imshow(np.asarray(img))
        ax.axis("off")
        rx, ry, rz = directions[aid]
        ax.set_title(f"{theta:+.2f}°  [{rx} {ry} {rz}]", fontsize=8.5, pad=1.5,
                     color="#111111")

    # shared colorbar: span the last two bottom cells and keep the bar narrow
    cax = fig.add_subplot(gs[2, 4:6])
    pos = cax.get_position()
    cax.set_position([pos.x0 + 0.80 * pos.width, pos.y0 + 0.08 * pos.height,
                      0.012, 0.84 * pos.height])
    norm = colors.Normalize(vmin=VMIN, vmax=VMAX)
    cb = colorbar.ColorbarBase(cax, cmap=plt.get_cmap("jet"), norm=norm,
                               orientation="vertical", ticks=CBAR_TICKS)
    cb.ax.set_ylim(CBAR_VMIN, CBAR_VMAX)
    cb.ax.set_title(r"$E_b^{\mathrm{H}}$ (eV)", fontsize=13, pad=8)
    cb.ax.yaxis.set_ticks_position("left")
    cb.ax.yaxis.set_label_position("left")
    cb.ax.tick_params(labelsize=10, direction="in", length=4)
    cb.outline.set_linewidth(1.0)
    for tick in CBAR_TICKS[1:-1]:
        cb.ax.axhline(tick, color="black", linewidth=0.7)

    out = ROOT / "analysis" / "figures" / "landscape_16angles_ppt.png"
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    print(out)


if __name__ == "__main__":
    main()
