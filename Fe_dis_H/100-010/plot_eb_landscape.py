#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Circular 2-D H-binding-energy map for one dislocation system.

The gray disks are Fe atoms from relaxed0.lmp (projected along z).  The small
colored disks are candidate T/O interstitial sites from results.csv, colored
by their single-H binding energy Eb.  Each colored disk is a separate
single-H calculation, not one H atom from a multi-H configuration.

Run in this batch folder (no arguments needed):
    python plot_eb_landscape.py

By default only one z layer near the middle of the periodic cell is shown,
which keeps the interstitial dots visually separate from the Fe atoms.
Use --all-z to project every z layer.

    python plot_eb_landscape.py --all-z
"""

from __future__ import annotations

import argparse
from io import StringIO
from pathlib import Path

import matplotlib

import config as cfg

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from matplotlib.patches import Circle


BASE_DIR = Path(cfg.BASE)
DEFAULT_RESULTS = BASE_DIR / "results.csv"
DEFAULT_STRUCTURE = BASE_DIR / "relaxed0.lmp"
DEFAULT_OUTPUT = BASE_DIR / cfg.LANDSCAPE_PNG

# Geometry from config.py (core position / plot radius)
DEFAULT_CORE_X = cfg.CORE_X
DEFAULT_CORE_Y = cfg.CORE_Y
DEFAULT_RADIUS = cfg.PLOT_RADIUS

# Reference-figure style.
CMAP = "jet"
VMIN, VMAX = -0.6, 0.6
FE_COLOR = "#a9a9a9"
FE_EDGE = "#7b7b7b"
FE_SIZE = 95          # scatter area, points^2
FE_HALO_SIZE = 150    # soft outer halo, gives the background some depth
SITE_SIZE = 14.0      # slightly larger relative to Fe than before
SITE_ALPHA = 1.0
SITE_EDGE_DARKEN = 0.55
SITE_HIGHLIGHT_SCALE = 0.26
SITE_HIGHLIGHT_LIGHTEN = 0.60
SITE_HIGHLIGHT_OFFSET = 0.085  # Angstrom, upper-left specular highlight


def read_lammps_dump(path: Path):
    """Read the lattice from relaxed0.lmp and return (fe_xy, box_lengths)."""
    with path.open("r", encoding="ascii", errors="ignore") as fh:
        lines = fh.readlines()

    n_atoms = int(lines[3].strip())
    box = []
    for i in (5, 6, 7):
        lo, hi = map(float, lines[i].split()[:2])
        box.append(hi - lo)
    zlo = float(lines[7].split()[0])

    atom_header = next(i for i, line in enumerate(lines) if line.startswith("ITEM: ATOMS"))
    labels = lines[atom_header].split()[2:]
    body = "".join(lines[atom_header + 1: atom_header + 1 + n_atoms])
    data = pd.read_csv(StringIO(body), sep=r"\s+", names=labels, engine="python")

    # This dump uses scaled coordinates (xs, ys, zs).  Fall back to x/y/z.
    if {"xs", "ys", "zs"}.issubset(data.columns):
        x = data["xs"].to_numpy() * box[0]
        y = data["ys"].to_numpy() * box[1]
    else:
        x = data["x"].to_numpy()
        y = data["y"].to_numpy()

    types = data["type"].to_numpy()
    # The H atom is type 2 in the model; all other types are Fe.
    fe = types != 2
    return np.column_stack([x[fe], y[fe]]), box, zlo


def read_sites(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, encoding="utf-8-sig")
    needed = {"kind", "x", "y", "z", "r_core", "Eb", "status"}
    missing = needed - set(df.columns)
    if missing:
        raise SystemExit(f"Missing columns in {path}: {sorted(missing)}")
    df = df[df["status"].astype(str).str.lower() == "ok"].copy()
    for col in ("x", "y", "z", "r_core", "Eb"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    # 位点位置用弛豫后的 H 位置 (x_H,y_H,z_H,r_final)；旧结果没有这些列时退回插入位点
    if {"x_H", "y_H", "z_H", "r_final"} <= set(df.columns):
        for col in ("x_H", "y_H", "z_H", "r_final"):
            df[col] = pd.to_numeric(df[col], errors="coerce")
        okh = df["x_H"].notna() & df["y_H"].notna() & df["z_H"].notna() & df["r_final"].notna()
        for src, dst in (("x_H", "x"), ("y_H", "y"), ("z_H", "z"), ("r_final", "r_core")):
            df.loc[okh, dst] = df.loc[okh, src]
    return df.dropna(subset=["x", "y", "z", "r_core", "Eb"])


def make_plot(sites: pd.DataFrame, fe_xy: np.ndarray, output: Path,
              title: str, core_x: float, core_y: float, radius: float,
              vmin: float, vmax: float) -> None:
    """Draw the circular site map with the Fe background and energy colorbar."""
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

    # Move everything to core-centred coordinates.
    sx = sites["x"].to_numpy() - core_x
    sy = sites["y"].to_numpy() - core_y
    fe_x = fe_xy[:, 0] - core_x
    fe_y = fe_xy[:, 1] - core_y

    # Circular clip path (also used for the black outline).
    border = Circle((0.0, 0.0), radius, transform=ax.transData,
                    facecolor="none", edgecolor="black",
                    linewidth=1.3, zorder=8)
    ax.add_patch(border)

    fe_r = np.hypot(fe_x, fe_y)
    fe_in = fe_r <= radius + 0.2

    # Several concentric, semi-transparent layers give the Fe disks a soft,
    # sphere-like shading instead of a flat monochrome dot.
    # The Fe spheres sit slightly in front of the site layer.  Higher
    # transparency lets the colored sites behind them remain visible, which
    # produces the translucent, layered look of the reference figure.
    layers = (
        (FE_HALO_SIZE, "#6f6f6f", 0.045, "none", 1.5),
        (FE_SIZE, FE_COLOR, 0.50, FE_EDGE, 6),
        (FE_SIZE * 0.66, "#c2c2c2", 0.20, "none", 7),
        (FE_SIZE * 0.36, "#d6d6d6", 0.08, "none", 8),
    )
    for size, color, alpha, edge, layer_order in layers:
        layer = ax.scatter(
            fe_x[fe_in], fe_y[fe_in],
            s=size, facecolors=color, edgecolors=edge,
            linewidths=0.55 if edge != "none" else 0.0,
            alpha=alpha, zorder=layer_order,
        )
        layer.set_clip_path(border)

    norm = Normalize(vmin=vmin, vmax=vmax)
    eb = sites["Eb"].to_numpy()
    rgb = plt.get_cmap(CMAP)(norm(eb))[:, :3]
    edge_rgb = rgb * SITE_EDGE_DARKEN
    white = np.ones_like(rgb)

    # A darker rim plus a small, offset specular highlight turns each flat
    # colored dot into a small rounded sphere.
    main_fc = np.column_stack([rgb, np.full(len(rgb), SITE_ALPHA)])
    edge_fc = np.column_stack([edge_rgb, np.full(len(rgb), 0.92)])
    main = ax.scatter(
        sx, sy, s=SITE_SIZE, marker="o",
        facecolors=main_fc, edgecolors=edge_fc,
        linewidths=0.35, zorder=4,
    )
    main.set_clip_path(border)

    light_rgb = rgb + (white - rgb) * SITE_HIGHLIGHT_LIGHTEN
    light_fc = np.column_stack([light_rgb, np.full(len(rgb), 0.78)])
    highlight = ax.scatter(
        sx - SITE_HIGHLIGHT_OFFSET, sy + SITE_HIGHLIGHT_OFFSET,
        s=SITE_SIZE * SITE_HIGHLIGHT_SCALE, marker="o",
        facecolors=light_fc, edgecolors="none",
        linewidths=0.0, zorder=5,
    )
    highlight.set_clip_path(border)

    ax.set_xlim(-radius - 0.75, radius + 0.75)
    ax.set_ylim(-radius - 0.75, radius + 0.75)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")

    # Dislocation name above the map (no panel letter by request).
    fig.text(0.405, 0.955, title, ha="center", va="center", fontsize=14)

    # Colormap scale, with black separators at major ticks as in the reference.
    sm = plt.cm.ScalarMappable(norm=norm, cmap=CMAP)
    cbar = fig.colorbar(sm, cax=cax, ticks=[-0.6, -0.3, 0.0, 0.3, 0.6])
    cbar.ax.set_title(r"$E_b^{\mathrm{H}}$ (eV)", fontsize=12, loc="left",
                      pad=9)
    cbar.ax.tick_params(labelsize=10.5, direction="in", length=4, width=1.0,
                        right=True, left=True, labelright=True, labelleft=False)
    cbar.outline.set_linewidth(1.1)
    for tick in (-0.3, 0.0, 0.3):
        cbar.ax.axhline(tick, color="black", linewidth=0.8)

    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=300, facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_RESULTS,
                        help="results.csv (default: beside this script)")
    parser.add_argument("--structure", type=Path, default=DEFAULT_STRUCTURE,
                        help="relaxed LAMMPS dump for the Fe background "
                             "(default: relaxed0.lmp beside this script)")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT,
                        help="output PNG path")
    parser.add_argument("--title", default=cfg.TITLE,
                        help="title above the circular map")
    parser.add_argument("--core-x", type=float, default=DEFAULT_CORE_X)
    parser.add_argument("--core-y", type=float, default=DEFAULT_CORE_Y)
    parser.add_argument("--radius", type=float, default=DEFAULT_RADIUS,
                        help="show sites within this distance of the core (Å)")
    parser.add_argument("--vmin", type=float, default=VMIN)
    parser.add_argument("--vmax", type=float, default=VMAX)
    parser.add_argument("--z-window", type=float, default=0.25,
                        help="half-thickness (Angstrom) of the z layer shown "
                             "around z = Lz/2; default 0.25")
    parser.add_argument("--all-z", action="store_true",
                        help="project all periodic z layers instead of one layer")
    args = parser.parse_args()

    if not args.input.exists():
        raise SystemExit(f"Input file not found: {args.input}")

    sites = read_sites(args.input)
    if sites.empty:
        raise SystemExit(f"No usable status=ok rows found in {args.input}")

    if not args.structure.exists():
        raise SystemExit(
            f"Fe structure not found: {args.structure}. "
            "Pass --structure or keep relaxed0.lmp in this folder."
        )
    fe_xy, box, zlo = read_lammps_dump(args.structure)

    # Only points inside the requested circular window are plotted.
    r = np.hypot(sites["x"] - args.core_x, sites["y"] - args.core_y)
    sites = sites[r <= args.radius].copy()

    # By default show one interstitial layer near the middle of the periodic
    # z cell.  Projecting every layer at once makes the map visually dense.
    lz = box[2]
    if not args.all_z:
        z_rel = np.mod(sites["z"].to_numpy() - zlo, lz)
        z_mid = lz / 2.0
        distance_to_mid = np.abs(z_rel - z_mid)
        in_layer = distance_to_mid <= args.z_window
        sites = sites[in_layer].copy()
        z_desc = f"one layer around z = {z_mid:.3f} +/- {args.z_window:.3f} A"
    else:
        z_desc = "all periodic z layers"

    if sites.empty:
        raise SystemExit("No sites remain after the radius/z-layer selection.")

    make_plot(sites, fe_xy, args.output, args.title,
              args.core_x, args.core_y, args.radius, args.vmin, args.vmax)

    n_fe = np.sum(np.hypot(fe_xy[:, 0] - args.core_x, fe_xy[:, 1] - args.core_y) <= args.radius + 0.2)
    print(f"z selection: {z_desc}")
    print(f"Fe atoms shown in circle: {n_fe}")
    print(f"sites plotted: {len(sites)} "
          f"(T={(sites['kind'] == 'T').sum()}, O={(sites['kind'] == 'O').sum()})")
    print(f"radius: {args.radius:.2f} Angstrom")
    print(f"Eb range: {sites['Eb'].min():.3f} .. {sites['Eb'].max():.3f} eV")
    print(f"saved: {args.output.resolve()}")


if __name__ == "__main__":
    main()
