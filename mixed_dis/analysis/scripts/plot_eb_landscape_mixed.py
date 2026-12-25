"""
plot_eb_landscape_mixed.py —— 按旧 111-110 的风格画每个角度的 H 结合能芯区地图。

数据来源：
    analysis/results/all_results.csv          # 必须含 x_H,y_H,z_H,r_final
    baseline/<id>/relaxed0_ref.data
    baseline/<id>/case.json

彩色点是弛豫后的 H 最终坐标，禁止使用插氢前的 sites.csv 坐标。

输出（只生成 all-z 版本）：
    analysis/figures/landscapes/eb_landscape_<id>_allz.png

用法：
    python analysis/scripts/plot_eb_landscape_mixed.py
    python analysis/scripts/plot_eb_landscape_mixed.py --angles u0_v-1,u1_v0,u2_v1
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.patches import Circle

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "common" / "tools"))
from find_sites import read_lammps_data, core_center

CMAP = "jet"
# 数据点颜色保持原来的绝对映射（-0.6 .. 0.6 eV），不随色条显示范围改变。
VMIN, VMAX = -0.60, 0.60
# 只裁切色条的显示范围：红色（0 .. 0.45）比蓝色（-0.20 .. 0）更长。
CBAR_VMIN, CBAR_VMAX = -0.20, 0.45
CBAR_TICKS = [-0.20, 0.0, 0.20, 0.40]
FE_COLOR = "#a9a9a9"
FE_EDGE = "#7b7b7b"
FE_SIZE = 180
FE_HALO_SIZE = 280
SITE_SIZE = 55
SITE_ALPHA = 1.0
SITE_EDGE_DARKEN = 0.55
SITE_HIGHLIGHT_SCALE = 0.26
SITE_HIGHLIGHT_LIGHTEN = 0.60
SITE_HIGHLIGHT_OFFSET = 0.085


def read_results(path):
    rows = []
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        missing = [c for c in ("x_H", "y_H", "z_H", "r_final")
                   if c not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit(
                f"{path} is missing {', '.join(missing)}; "
                "the landscape requires the relaxed H coordinates."
            )
        for r in reader:
            if r.get("status") != "ok":
                continue
            rows.append({
                "angle": r["angle"],
                "kind": r["kind"],
                "idx": r["idx"],
                "x": float(r["x_H"]), "y": float(r["y_H"]), "z": float(r["z_H"]),
                "r_final": float(r["r_final"]),
                "Eb": float(r["Eb"]),
            })
    return rows


def make_plot(sites, fe_xy, output, title, radius, vmin, vmax):
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "mathtext.default": "regular",
        "axes.unicode_minus": True,
        "figure.facecolor": "white",
    })

    fig = plt.figure(figsize=(5.8, 5.25), dpi=300)
    ax = fig.add_axes([0.02, 0.04, 0.79, 0.83])
    cax = fig.add_axes([0.865, 0.13, 0.030, 0.73])

    sx = np.array([s["x"] for s in sites]) - 0.0
    sy = np.array([s["y"] for s in sites]) - 0.0
    # The callers already shift coordinates to the core center.
    fe_x = fe_xy[:, 0]
    fe_y = fe_xy[:, 1]

    border = Circle((0.0, 0.0), radius, transform=ax.transData,
                    facecolor="none", edgecolor="black",
                    linewidth=1.3, zorder=8)
    ax.add_patch(border)

    fe_r = np.hypot(fe_x, fe_y)
    fe_in = fe_r <= radius + 0.2

    layers = (
        (FE_HALO_SIZE, "#6f6f6f", 0.025, "none", 1.5),
        (FE_SIZE, FE_COLOR, 0.25, FE_EDGE, 6),
        (FE_SIZE * 0.66, "#c2c2c2", 0.08, "none", 7),
        (FE_SIZE * 0.36, "#d6d6d6", 0.03, "none", 8),
    )
    for size, color, alpha, edge, layer_order in layers:
        layer = ax.scatter(fe_x[fe_in], fe_y[fe_in], s=size,
                           facecolors=color, edgecolors=edge,
                           linewidths=0.55 if edge != "none" else 0.0,
                           alpha=alpha, zorder=layer_order)
        layer.set_clip_path(border)

    norm = Normalize(vmin=vmin, vmax=vmax)
    eb = np.array([s["Eb"] for s in sites])
    rgb = plt.get_cmap(CMAP)(norm(eb))[:, :3]
    edge_rgb = rgb * SITE_EDGE_DARKEN
    white = np.ones_like(rgb)

    main_fc = np.column_stack([rgb, np.full(len(rgb), SITE_ALPHA)])
    edge_fc = np.column_stack([edge_rgb, np.full(len(rgb), 0.92)])
    main = ax.scatter(sx, sy, s=SITE_SIZE, marker="o",
                      facecolors=main_fc, edgecolors=edge_fc,
                      linewidths=0.35, zorder=4)
    main.set_clip_path(border)

    light_rgb = rgb + (white - rgb) * SITE_HIGHLIGHT_LIGHTEN
    light_fc = np.column_stack([light_rgb, np.full(len(rgb), 0.78)])
    highlight = ax.scatter(sx - SITE_HIGHLIGHT_OFFSET, sy + SITE_HIGHLIGHT_OFFSET,
                           s=SITE_SIZE * SITE_HIGHLIGHT_SCALE, marker="o",
                           facecolors=light_fc, edgecolors="none",
                           linewidths=0.0, zorder=5)
    highlight.set_clip_path(border)

    ax.set_xlim(-radius - 0.75, radius + 0.75)
    ax.set_ylim(-radius - 0.75, radius + 0.75)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")

    fig.text(0.405, 0.955, title, ha="center", va="center", fontsize=14)

    sm = plt.cm.ScalarMappable(norm=norm, cmap=CMAP)
    cbar = fig.colorbar(sm, cax=cax, ticks=CBAR_TICKS)
    cbar.ax.set_ylim(CBAR_VMIN, CBAR_VMAX)
    cbar.ax.set_title(r"$E_b^{\mathrm{H}}$ (eV)", fontsize=12, loc="left",
                      pad=9)
    cbar.ax.tick_params(labelsize=10.5, direction="in", length=4, width=1.0,
                        right=True, left=True, labelright=True, labelleft=False)
    cbar.outline.set_linewidth(1.1)
    for tick in CBAR_TICKS[1:-1]:
        cbar.ax.axhline(tick, color="black", linewidth=0.8)

    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=300, facecolor="white")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--angles", default=None, help="comma-separated ids; default all")
    ap.add_argument("--radius", type=float, default=7.0)
    ap.add_argument("--vmin", type=float, default=VMIN)
    ap.add_argument("--vmax", type=float, default=VMAX)
    args = ap.parse_args()

    all_rows = read_results(ROOT / "analysis" / "results" / "all_results.csv")
    angles = sorted({r["angle"] for r in all_rows})
    if args.angles:
        wanted = {x.strip() for x in args.angles.split(",")}
        angles = [a for a in angles if a in wanted]

    outdir = ROOT / "analysis" / "figures" / "landscapes"
    outdir.mkdir(parents=True, exist_ok=True)

    for aid in angles:
        meta = json.loads((ROOT / "baseline" / aid / "case.json").read_text())
        box, atom_rows = read_lammps_data(ROOT / "baseline" / aid / "relaxed0_ref.data")
        core_x, core_y = core_center(meta)
        fe = np.array([[r[2] - core_x, r[3] - core_y] for r in atom_rows if r[1] != 2])
        sites = []
        for r in all_rows:
            if r["angle"] != aid:
                continue
            if r["r_final"] > args.radius:
                continue
            sites.append(dict(r))
        # shift to dislocation-center coordinates
        for r in sites:
            r["x"] -= core_x
            r["y"] -= core_y
        if not sites:
            print(f"{aid}: no sites; skip")
            continue

        theta = float(meta["theta_deg"])
        if abs(theta + 90.0) < 1e-6:
            label = "Edge"
        elif abs(theta) < 1e-6:
            label = "Screw"
        else:
            label = "Mixed"
        title = f"{label} {{1-10}}<111>/2, theta = {theta:.2f} deg"
        make_plot(sites, fe, outdir / f"eb_landscape_{aid}_allz.png", title,
                  args.radius, args.vmin, args.vmax)
        print(f"{aid}: theta={theta:.2f} all_z={len(sites)}")

    print(f"wrote {outdir}")


if __name__ == "__main__":
    main()
