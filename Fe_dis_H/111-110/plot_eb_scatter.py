# -*- coding: utf-8 -*-
"""
One-panel version of the four-panel Fe-H dislocation binding-energy figure.

Input : results.csv with at least columns kind, r_core, Eb, status.
Output: a 300-dpi PNG using the reference figure's visual grammar.

Run in this batch folder (reads/writes next to this script by default):
    python plot_one_panel.py

Override the defaults if needed:
    python plot_one_panel.py --input results.csv --output another_name.png

The only data-dependent choices are kept near the top of main(), so the
figure can be reused for the other three dislocation systems.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib

import config as cfg

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator


# ---------------------------------------------------------------------------
# Reference-figure style
# ---------------------------------------------------------------------------
TIS_COLOR = "#1b3390"   # dark blue, open left-pointing triangle
OIS_COLOR = "#c62d2d"   # dark red,  open right-pointing triangle
MARKER_SIZE = 22        # scatter area in pt^2
MARKER_EDGE_WIDTH = 0.65

# Use this script's own folder, so it works regardless of the current directory.
SCRIPT_DIR = Path(cfg.BASE)
DEFAULT_INPUT = SCRIPT_DIR / "results.csv"
DEFAULT_OUTPUT = SCRIPT_DIR / cfg.SCATTER_PNG


def read_ok_rows(path: Path) -> list[dict]:
    """Read results.csv, drop failed minimisations, and coerce numeric fields."""
    rows = []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            if row.get("status", "").strip().lower() != "ok":
                continue
            try:
                row["r_core"] = float(row["r_core"])
                row["Eb"] = float(row["Eb"])
            except (TypeError, ValueError):
                continue
            # 距离用弛豫后的 H 位置（r_final）；旧结果没有这一列时才退回插入位点的 r_core
            rf = row.get("r_final", "")
            if rf not in ("", None):
                try:
                    row["r_core"] = float(rf)
                except ValueError:
                    pass
            rows.append(row)
    return rows


def configure_axes(ax, x_max: float, y_min: float, y_max: float) -> None:
    """All four spines, inward major+minor ticks, no grid: the reference look."""
    ax.set_xlim(0, x_max)
    ax.set_ylim(y_min, y_max)

    ax.xaxis.set_major_locator(MultipleLocator(2))
    ax.xaxis.set_minor_locator(MultipleLocator(0.5))
    ax.yaxis.set_major_locator(MultipleLocator(0.1))
    ax.yaxis.set_minor_locator(MultipleLocator(0.05))

    ax.tick_params(which="major", direction="in", length=4.0, width=1.0,
                   top=True, right=True, labelsize=9.5)
    ax.tick_params(which="minor", direction="in", length=2.0, width=0.8,
                   top=True, right=True)

    for spine in ax.spines.values():
        spine.set_linewidth(1.15)

    ax.grid(False)
    ax.axhline(0.0, color="black", linewidth=0.85, zorder=0)


def make_figure(rows: list[dict], output: Path, title: str,
                x_max: float, y_min: float, y_max: float) -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "mathtext.default": "regular",
        "axes.unicode_minus": True,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })

    fig, ax = plt.subplots(figsize=(5.4, 4.15), dpi=300)

    groups = {
        "TIS": ([r for r in rows if r["kind"] == "T"], TIS_COLOR, "<"),
        "OIS": ([r for r in rows if r["kind"] == "O"], OIS_COLOR, ">"),
    }
    for label, (data, color, marker) in groups.items():
        ax.scatter(
            [r["r_core"] for r in data],
            [r["Eb"] for r in data],
            s=MARKER_SIZE,
            marker=marker,
            facecolors="none",
            edgecolors=color,
            linewidths=MARKER_EDGE_WIDTH,
            label=label,
            zorder=3,
        )

    configure_axes(ax, x_max, y_min, y_max)

    ax.set_xlabel("Distance to dislocation (Å)", fontsize=11.0, labelpad=7)
    ax.set_ylabel("H binding energy (eV/H)", fontsize=11.0, labelpad=6)

    # Panel title sits inside the axes at the upper right, like the reference.
    ax.text(0.985, 0.985, title, transform=ax.transAxes, ha="right", va="top",
            fontsize=11.0)

    # Frameless legend just below the title, with the open-triangle symbols.
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.95), frameon=False,
              fontsize=10.0, handletextpad=0.5, borderaxespad=0.3,
              labelspacing=0.4)

    fig.tight_layout(pad=0.75)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=300, facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT,
                        help="results.csv from the LAMMPS batch "
                             "(default: results.csv beside this script)")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT,
                        help="output PNG path "
                             f"(default: {cfg.SCATTER_PNG} beside this script)")
    parser.add_argument("--title", default=cfg.TITLE,
                        help="panel title printed inside the axes")
    parser.add_argument("--x-max", type=float, default=18.2,
                        help="right x limit; 18.2 keeps markers at r≈18 unclipped")
    parser.add_argument("--y-min", type=float, default=-0.4,
                        help="lower y limit; set from the data, not from the reference")
    parser.add_argument("--y-max", type=float, default=0.6)
    args = parser.parse_args()

    if not args.input.exists():
        raise SystemExit(f"Input file not found: {args.input}")

    rows = read_ok_rows(args.input)
    if not rows:
        raise SystemExit(f"No usable status=ok rows found in {args.input}")

    make_figure(rows, args.output, args.title, args.x_max, args.y_min, args.y_max)

    n_t = sum(r["kind"] == "T" for r in rows)
    n_o = sum(r["kind"] == "O" for r in rows)
    eb = [r["Eb"] for r in rows]
    print(f"plotted rows: {len(rows)} (T={n_t}, O={n_o})")
    print(f"r_core range: {min(r['r_core'] for r in rows):.3f} .. "
          f"{max(r['r_core'] for r in rows):.3f} Angstrom")
    print(f"Eb range: {min(eb):.3f} .. {max(eb):.3f} eV")
    print(f"saved: {args.output.resolve()}")


if __name__ == "__main__":
    main()
