"""
plot_slip_plane_16_directions.py
在 {1-10} 滑移面（x = y）内画出：
  - BCC Fe 面内原子
  - 柏氏矢量方向 [111]（蓝）
  - 参考矢量方向 [11-2]（绿）
  - 本周 16 个约化位错线方向 ξ（红），等长显示
  - 每个 ξ 与 [111] 的带符号夹角 θ
无坐标轴。
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
import matplotlib.patheffects as pe

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis" / "slip_plane_16_directions.png"
CSV_OUT = ROOT / "analysis" / "slip_plane_16_reduced_vectors.csv"

R_ATOMS = 13.0
R_ARROW = 9.0
R_LABEL_EVEN = 10.8
R_LABEL_ODD = 10.0
R_REF = 11.5
S_ATOM = 135

# 面内正交基：e1 = [111]/√3，e2 = [11-2]/√6
E1 = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
E2 = np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0)

# 16 个角度列表
RAW = [
    ("u0_v-1", 0, -1), ("u1_v-2", 1, -2), ("u1_v-1", 1, -1),
    ("u2_v-1", 2, -1), ("u4_v-1", 4, -1), ("u1_v0", 1, 0),
    ("u4_v1", 4, 1), ("u2_v1", 2, 1), ("u1_v1", 1, 1),
    ("u1_v2", 1, 2), ("u8_v1", 8, 1), ("u7_v-1", 7, -1),
    ("u3_v2", 3, 2), ("u3_v-2", 3, -2), ("u1_v-4", 1, -4),
    ("u1_v4", 1, 4),
]

def theta_of(u, v):
    return math.degrees(math.atan2(math.sqrt(2.0) * v, u))

def gcd3(a, b, c):
    return math.gcd(math.gcd(abs(a), abs(b)), abs(c))

def reduced_uvw(u, v):
    x, y, z = u + v, u + v, u - 2 * v
    g = gcd3(x, y, z)
    return (x // g, y // g, z // g), g, (x, y, z)

def fmt_angle(a):
    return f"{a:.2f}".replace("-", "−") + "°"

def plane_atoms(radius):
    out = []
    lim = int(math.ceil(radius))
    for i in range(-lim, lim + 1):
        for j in range(-lim, lim + 1):
            for k in range(-lim, lim + 1):
                for dx, dy, dz in ((0.0, 0.0, 0.0), (0.5, 0.5, 0.5)):
                    x, y, z = i + dx, j + dy, k + dz
                    if abs(x - y) > 1e-9:
                        continue
                    if x * x + y * y + z * z > radius * radius + 1e-9:
                        continue
                    r = np.array([x, y, z])
                    out.append((float(r @ E1), float(r @ E2)))
    return out

def add_arrow(ax, x, y, color, lw, dashed=False, zorder=4):
    arr = FancyArrowPatch(
        (0.0, 0.0), (x, y),
        arrowstyle="-|>",
        mutation_scale=10.5,
        linewidth=lw,
        color=color,
        linestyle=(0, (5, 2.5)) if dashed else "-",
        shrinkA=0, shrinkB=0,
        zorder=zorder,
        joinstyle="miter",
    )
    arr.set_path_effects([pe.withStroke(linewidth=lw + 2.2, foreground="white")])
    ax.add_patch(arr)

def main():
    rows = []
    for aid, u, v in RAW:
        (rx, ry, rz), g, (x, y, z) = reduced_uvw(u, v)
        rows.append({
            "id": aid, "u": u, "v": v,
            "theta_deg": theta_of(u, v),
            "xi_x": x, "xi_y": y, "xi_z": z,
            "gcd": g,
            "red_x": rx, "red_y": ry, "red_z": rz,
            "red_norm": math.sqrt(rx * rx + ry * ry + rz * rz),
        })
    rows.sort(key=lambda r: r["theta_deg"])

    # reduced vector CSV
    with open(CSV_OUT, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["id", "u", "v", "theta_deg",
                        "xi_x", "xi_y", "xi_z", "gcd",
                        "red_x", "red_y", "red_z", "red_norm"],
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)

    fig, ax = plt.subplots(figsize=(9.0, 9.0), dpi=300)
    fig.patch.set_facecolor("white")
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    ax.set_facecolor("white")

    # Fe atoms on {1-10}
    pts = np.asarray(plane_atoms(R_ATOMS))
    ax.scatter(
        pts[:, 0], pts[:, 1],
        s=S_ATOM,
        facecolors="#cbd5e1",
        edgecolors="#74859b",
        linewidths=0.55,
        zorder=1,
        clip_on=False,
    )

    # b || [111] and reference [11-2]
    add_arrow(ax, R_REF, 0.0, "#2563eb", 2.2, dashed=True, zorder=4)
    add_arrow(ax, 0.0, R_REF, "#10b981", 2.2, dashed=True, zorder=4)

    # 16 dislocation-line directions, equal display length
    for i, r in enumerate(rows):
        th = math.radians(r["theta_deg"])
        add_arrow(ax, R_ARROW * math.cos(th), R_ARROW * math.sin(th),
                  "#ef4444", 1.75, dashed=False, zorder=5)

    # angle labels, alternating radii to reduce overlap
    for i, r in enumerate(rows):
        th = math.radians(r["theta_deg"])
        rr = R_LABEL_EVEN if i % 2 == 0 else R_LABEL_ODD
        x, y = rr * math.cos(th), rr * math.sin(th)
        c, s = math.cos(th), math.sin(th)
        ha = "left" if c > 0.25 else ("right" if c < -0.25 else "center")
        va = "bottom" if s > 0.25 else ("top" if s < -0.25 else "center")
        if abs(r["theta_deg"]) < 1e-6:
            va = "top"
        ax.text(
            x, y, fmt_angle(r["theta_deg"]),
            ha=ha, va=va, fontsize=9.2, color="#172033",
            zorder=7,
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.80),
        )

    # reference labels
    ax.text(
        R_REF + 0.20, 2.8, "b ∥ [111]",
        ha="left", va="bottom", fontsize=10.5, color="#1d4ed8",
        zorder=8,
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.86),
    )
    ax.text(
        0.55, R_REF + 0.15, "[11-2]",
        ha="left", va="bottom", fontsize=10.5, color="#047857",
        zorder=8,
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.86),
    )

    # no axes / ticks / frame
    ax.set_axis_off()
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-15.5, 15.5)
    ax.set_ylim(-15.5, 15.5)

    fig.savefig(OUT, dpi=300, facecolor="white")
    plt.close(fig)
    print(OUT)
    print(CSV_OUT)

    print("angle count:", len(rows))
    print("Fe atoms:", len(pts))

if __name__ == "__main__":
    main()
