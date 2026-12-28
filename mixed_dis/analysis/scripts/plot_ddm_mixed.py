"""
plot_ddm_mixed.py —— 16 角度混合位错的差分位移图（Vitek 1970 / atomman）。

默认读取：
    baseline/<id>/relaxed0_ref.data
    baseline/<id>/case.json

完美参考晶格由 case.json 的取向和周期直接生成，使用 atomman 的
DifferentialDisplacement 计算完整的 3D 差分位移矢量，按完整 Burgers
矢量 b = a0/2[111] 取分量并折叠到 ±b/2，再按完整周期投影绘图。

绘制风格使用 atomman.defect.DifferentialDisplacement.plot：
    箭头沿近邻原子在投影面上的连线方向，长度由 Δ_b 决定；
    arrowscale 只是绘图缩放，不改变物理差分位移。

需要 Anaconda Python（atomman、scipy、matplotlib、numpy）。

输出：
    analysis/results/ddm/<id>_ddm.npz
    analysis/results/ddm_summary.csv
    analysis/figures/ddm/ddm_<id>.png
    analysis/figures/ddm_16angles.png
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.cm as cm

# atomman 1.5.4 still calls matplotlib.cm.get_cmap, removed in matplotlib 3.11.
if not hasattr(cm, "get_cmap"):
    cm.get_cmap = matplotlib.colormaps.get_cmap

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "common" / "tools"))
import atomman as am
from find_sites import read_lammps_data
from geometry import A0


def read_angles(root, requested):
    path = root / "angles.csv"
    rows = list(csv.DictReader(open(path, encoding="utf-8-sig")))
    if requested:
        wanted = set(requested)
        rows = [r for r in rows if r["id"].strip() in wanted]
    rows.sort(key=lambda r: float(r["theta_deg"]))
    return rows


def read_relaxed(path):
    _, rows = read_lammps_data(path)
    arr = np.asarray(rows, dtype=float)
    return arr[:, 2:5], arr[:, 1].astype(int)


def core_center(case):
    xc = case.get("xc")
    yc = case.get("yc")
    if xc is None or yc is None:
        xc = case["xdis"] if xc is None else xc
        yc = case["ydis"] if yc is None else yc
    return float(xc), float(yc)


def initial_position(case):
    return (
        float(case.get("xdis", case.get("xc", 0.0))),
        float(case.get("ydis", case.get("yc", 0.0))),
    )


def atom_colormap(args):
    return matplotlib.colormaps.get_cmap(args.atomcmap)


def add_angle_colorbar(fig, ax, pz, args):
    if args.atomcolor:
        return
    sm = cm.ScalarMappable(
        norm=Normalize(vmin=0.0, vmax=pz),
        cmap=atom_colormap(args),
    )
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("z (Å, perfect lattice)", fontsize=8)
    cbar.ax.tick_params(labelsize=7)


def add_shared_colorbar(fig, cax, args):
    if args.atomcolor:
        return
    sm = cm.ScalarMappable(
        norm=Normalize(vmin=0.0, vmax=1.0),
        cmap=atom_colormap(args),
    )
    sm.set_array([])
    cbar = fig.colorbar(sm, cax=cax)
    cbar.ax.set_title("z / pz", fontsize=13, pad=8)
    cbar.ax.yaxis.set_ticks_position("left")
    cbar.ax.yaxis.set_label_position("left")
    cbar.ax.tick_params(
        labelsize=10, direction="in", length=4, width=1.0,
        right=True, left=True, labelleft=True, labelright=False,
    )
    cbar.outline.set_linewidth(1.0)


def perfect_bcc_lattice(case):
    axes = np.array([
        [case["x1"], case["x2"], case["x3"]],
        [case["y1"], case["y2"], case["y3"]],
        [case["z1"], case["z2"], case["z3"]],
    ], dtype=float)
    axes /= np.sqrt((axes * axes).sum(axis=1))[:, None]

    periods = np.array([case["px"], case["py"], case["pz"]], dtype=float)
    corners = np.array(
        [[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)],
        dtype=float,
    ) * periods

    cubic_corners = np.zeros((8, 3), dtype=float)
    for k in range(3):
        cubic_corners += corners[:, k:k + 1] * axes[k][None, :]

    scaled = cubic_corners / (A0 / 2.0)
    nlo = np.floor(scaled.min(axis=0)).astype(int) - 2
    nhi = np.ceil(scaled.max(axis=0)).astype(int) + 2

    vals = []
    for n1 in range(nlo[0], nhi[0] + 1):
        for n2 in range(nlo[1], nhi[1] + 1):
            for n3 in range(nlo[2], nhi[2] + 1):
                if (n1 - n2) % 2 or (n2 - n3) % 2:
                    continue
                r = np.array([n1, n2, n3], dtype=float) * (A0 / 2.0)
                vals.append([
                    float(r[0] * axes[i, 0] + r[1] * axes[i, 1] + r[2] * axes[i, 2])
                    for i in range(3)
                ])

    vals = np.asarray(vals, dtype=float)
    tol = 1e-6
    vals = vals[np.all((vals >= -tol) & (vals < periods + tol), axis=1)] % periods
    vals[vals >= periods - 1e-6] = 0.0
    vals[vals < 1e-6] = 0.0
    basis = np.unique(np.round(vals, 8), axis=0)

    expected = round(periods.prod() / (A0 ** 3 / 2.0))
    if len(basis) != expected:
        raise RuntimeError(f"perfect lattice basis count {len(basis)} != {expected}")

    cell = (int(case["xcell"]), int(case["ycell"]), int(case["zcell"]))
    points = []
    for ix in range(cell[0]):
        for iy in range(cell[1]):
            for iz in range(cell[2]):
                points.append(basis + np.array([ix * periods[0], iy * periods[1], iz * periods[2]]))
    return np.concatenate(points)


def build_dd(case, relaxed_pos):
    box_limits = np.array([case["xbox"], case["ybox"], case["zbox"]], dtype=float)
    perfect = perfect_bcc_lattice(case)
    tree = cKDTree(perfect % box_limits, boxsize=box_limits)
    match_dist, match_idx = tree.query(relaxed_pos % box_limits, k=1)
    if len(set(match_idx.tolist())) != len(relaxed_pos):
        raise RuntimeError("multiple relaxed atoms matched the same perfect lattice site")

    xc, yc = core_center(case)
    radial = np.hypot(relaxed_pos[:, 0] - xc, relaxed_pos[:, 1] - yc)
    core_match = match_dist[radial < 10.0]
    core_match_max = float(core_match.max()) if core_match.size else float("nan")

    box = am.Box(
        xlo=0.0, xhi=box_limits[0],
        ylo=0.0, yhi=box_limits[1],
        zlo=0.0, zhi=box_limits[2],
    )
    system1 = am.System(
        atoms=am.Atoms(
            natoms=len(relaxed_pos),
            atype=np.ones(len(relaxed_pos), dtype=int),
            pos=relaxed_pos,
        ),
        box=box,
        pbc=(True, True, True),
    )
    system0 = am.System(
        atoms=am.Atoms(
            natoms=len(relaxed_pos),
            atype=np.ones(len(relaxed_pos), dtype=int),
            pos=perfect[match_idx],
        ),
        box=box,
        pbc=(True, True, True),
    )

    neighbors = system0.neighborlist(cutoff=0.9 * A0)
    dd = am.defect.DifferentialDisplacement(
        system0, system1, neighbors=neighbors, reference=1
    )
    return dd, core_match_max


def b_vector(case):
    b = np.array([case["bx"], case["by"], case["bz"]], dtype=float)
    return b, float(np.sqrt((b * b).sum()))


def title_for(case):
    z = (case["z1"], case["z2"], case["z3"])
    return (
        f"{case['id']}   θ={float(case['theta_deg']):.2f}°   "
        f"line [{z[0]} {z[1]} {z[2]}]"
    )


def draw_dd(ax, dd, case, xc, yc, radius, args):
    b, b_norm = b_vector(case)
    dd.plot(
        component=b,
        ddmax=b_norm / 2.0,
        plotxaxis="x",
        plotyaxis="y",
        xlim=(xc - radius, xc + radius),
        ylim=(yc - radius, yc + radius),
        zlim=(0.0, float(case["pz"])),
        arrowscale=args.arrowscale,
        arrowwidth=args.arrowwidth,
        use0z=True,
        atomsize=args.atomsize,
        atomcolor=args.atomcolor,
        atomcmap=None if args.atomcolor else args.atomcmap,
        matplotlib_axes=ax,
    )
    x0, y0 = initial_position(case)
    ax.plot(
        [x0], [y0],
        marker="+",
        color="white",
        markersize=13.0,
        markeredgewidth=3.0,
        linestyle="none",
        zorder=10,
    )
    ax.plot(
        [x0], [y0],
        marker="+",
        color="red",
        markersize=9.5,
        markeredgewidth=1.7,
        linestyle="none",
        zorder=11,
        label="Initial position",
    )
    ax.set_aspect("equal")


def save_ddm_data(path, dd, case, relaxed_pos, relaxed_types, xc, yc, radius):
    b, b_norm = b_vector(case)
    bhat = b / b_norm
    keep_arrow = (
        (dd.arrowcenters[:, 0] - xc) ** 2
        + (dd.arrowcenters[:, 1] - yc) ** 2
        <= (radius + 2.0) ** 2
    )
    keep_atom = (
        (relaxed_pos[:, 0] - xc) ** 2
        + (relaxed_pos[:, 1] - yc) ** 2
        <= (radius + 2.0) ** 2
    )
    delta_b = dd.ddvectors @ bhat
    np.savez_compressed(
        path,
        ddvectors=dd.ddvectors[keep_arrow],
        arrowcenters=dd.arrowcenters[keep_arrow],
        arrowuvectors=dd.arrowuvectors[keep_arrow],
        delta_b=delta_b[keep_arrow],
        atom_pos=relaxed_pos[keep_atom],
        atom_type=relaxed_types[keep_atom],
        b=b,
        b_norm=b_norm,
        pz=float(case["pz"]),
        xc=xc,
        yc=yc,
        theta_deg=float(case["theta_deg"]),
        radius_save=radius + 2.0,
    )
    return int(keep_arrow.sum())


def plot_angle(dd, case, xc, yc, radius, out_path, args):
    fig, ax = plt.subplots(figsize=(args.figsize, args.figsize))
    draw_dd(ax, dd, case, xc, yc, radius, args)
    ax.set_xlabel("x (Å)")
    ax.set_ylabel("y (Å)")
    ax.set_title(title_for(case), fontsize=9)
    ax.legend(
        loc="upper right",
        frameon=True,
        framealpha=0.85,
        edgecolor="none",
        fontsize=7,
        handletextpad=0.2,
        borderpad=0.2,
    )
    add_angle_colorbar(fig, ax, float(case["pz"]), args)
    fig.tight_layout()
    fig.savefig(out_path, dpi=args.dpi)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--angles", default="")
    ap.add_argument("--radius", type=float, default=6.0)
    ap.add_argument("--arrowscale", type=float, default=2.0)
    ap.add_argument("--arrowwidth", type=float, default=0.003)
    ap.add_argument("--atomsize", type=float, default=0.25)
    ap.add_argument("--atomcmap", default="hsv")
    ap.add_argument("--atomcolor", default=None)
    ap.add_argument("--figsize", type=float, default=6.0)
    ap.add_argument("--dpi", type=int, default=200)
    ap.add_argument("--overview-dpi", type=int, default=300)
    args = ap.parse_args()

    root = Path(args.root).resolve()
    requested = [s.strip() for s in args.angles.split(",") if s.strip()]
    rows = read_angles(root, requested)
    if not rows:
        raise SystemExit("no angles selected")

    results_dir = root / "analysis" / "results"
    ddm_dir = results_dir / "ddm"
    figures_dir = root / "analysis" / "figures" / "ddm"
    ddm_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    fig_over = plt.figure(figsize=(13.333, 7.5), dpi=300, facecolor="white")
    gs = fig_over.add_gridspec(
        3, 6, left=0.008, right=0.992, top=0.970, bottom=0.015,
        wspace=0.05, hspace=0.17,
    )
    axes_over = [fig_over.add_subplot(gs[i // 6, i % 6]) for i in range(16)]
    summary = []

    for idx, row in enumerate(rows):
        cid = row["id"].strip()
        bdir = root / "baseline" / cid
        case = json.loads((bdir / "case.json").read_text(encoding="utf-8"))
        case["id"] = cid
        relaxed_pos, relaxed_types = read_relaxed(bdir / "relaxed0_ref.data")
        xc, yc = core_center(case)

        dd, core_match_max = build_dd(case, relaxed_pos)

        plot_angle(
            dd, case, xc, yc, args.radius,
            figures_dir / f"ddm_{cid}.png", args,
        )

        ax_over = axes_over[idx]
        draw_dd(ax_over, dd, case, xc, yc, args.radius, args)
        ax_over.set_xticks([])
        ax_over.set_yticks([])
        ax_over.set_title(
            f"{float(case['theta_deg']):+.2f}°  "
            f"[{case['z1']} {case['z2']} {case['z3']}]",
            fontsize=8.5,
            pad=1.5,
            color="#111111",
        )

        n_arrows = save_ddm_data(
            ddm_dir / f"{cid}_ddm.npz",
            dd, case, relaxed_pos, relaxed_types,
            xc, yc, args.radius,
        )
        b, b_norm = b_vector(case)
        summary.append({
            "id": cid,
            "theta_deg": float(case["theta_deg"]),
            "u": case["u"],
            "v": case["v"],
            "z1": case["z1"],
            "z2": case["z2"],
            "z3": case["z3"],
            "bx": b[0],
            "by": b[1],
            "bz": b[2],
            "b_norm": b_norm,
            "pz": float(case["pz"]),
            "n_atoms": len(relaxed_pos),
            "n_arrow_points": n_arrows,
            "core_match_max": core_match_max,
        })
        print(
            f"{cid}: atoms={len(relaxed_pos)} arrows={n_arrows} "
            f"core_match_max={core_match_max:.3f}",
            flush=True,
        )

    for ax in axes_over[len(rows):]:
        ax.axis("off")

    cbar_cell = fig_over.add_subplot(gs[2, 4:6])
    cbar_cell.axis("off")
    pos = cbar_cell.get_position()
    colorbar_ax = fig_over.add_axes([
        pos.x0 + 0.80 * pos.width,
        pos.y0 + 0.08 * pos.height,
        0.012,
        0.84 * pos.height,
    ])
    add_shared_colorbar(fig_over, colorbar_ax, args)
    cbar_cell.legend(
        handles=[Line2D(
            [0], [0], marker="+", color="red", linestyle="none",
            markersize=9.5, markeredgewidth=1.6, label="Initial position",
        )],
        loc="center left",
        bbox_to_anchor=(0.02, 0.5),
        frameon=False,
        fontsize=10,
        handletextpad=0.3,
    )
    overview_name = "ddm_16angles.png" if len(rows) == 16 else "ddm_overview.png"
    fig_over.savefig(
        root / "analysis" / "figures" / overview_name,
        dpi=args.overview_dpi,
        facecolor="white",
    )
    plt.close(fig_over)

    fields = [
        "id", "theta_deg", "u", "v", "z1", "z2", "z3",
        "bx", "by", "bz", "b_norm", "pz",
        "n_atoms", "n_arrow_points", "core_match_max",
    ]
    with open(results_dir / "ddm_summary.csv", "w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(summary)

    print(root / "analysis" / "figures" / overview_name)
    print(results_dir / "ddm_summary.csv")


if __name__ == "__main__":
    main()
