import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.font_manager import FontProperties
from pathlib import Path

OUT = Path(r"C:\Users\32805\Desktop\Fe_H\MS\mixed_dis\docs")
OUT.mkdir(parents=True, exist_ok=True)

FONT = r"C:\Windows\Fonts\msyh.ttc"
FONT_B = r"C:\Windows\Fonts\msyhbd.ttc"
fp = lambda s, b=False: FontProperties(fname=FONT_B if b else FONT, size=s)

fig, ax = plt.subplots(figsize=(20, 8.6), dpi=180)
fig.patch.set_facecolor("#FFFFFF")
ax.set_facecolor("#FFFFFF")
ax.set_xlim(0, 100)
ax.set_ylim(23, 100)
ax.axis("off")

# Palette
DARK = "#263238"
GRAY = "#546E7A"
GREEN_F, GREEN_E = "#E8F5E9", "#2E7D32"
ORANGE_F, ORANGE_E = "#FFF3E0", "#EF6C00"
BLUE_F, BLUE_E = "#E3F2FD", "#1565C0"
RED_F, RED_E = "#FFEBEE", "#C62828"
PURPLE_F, PURPLE_E = "#F3E5F5", "#6A1B9A"
INPUT_F, INPUT_E = "#F5F5F5", "#546E7A"
ENV_F, ENV_E = "#FAFAFA", "#B0BEC5"
ARROW = "#607D8B"
WHITE = "#FFFFFF"


def box(x, y, w, h, face, edge, lw=1.6, dashed=False, alpha=1.0):
    p = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.0,rounding_size=1.0",
        linewidth=lw, edgecolor=edge, facecolor=face,
        linestyle=(0, (5, 3)) if dashed else "solid",
        alpha=alpha, zorder=1,
    )
    ax.add_patch(p)
    return p


def text(x, y, s, size=10, bold=False, color=DARK, ha="left", va="top",
         linespacing=1.35, rotation=0, bbox=None, zorder=4):
    return ax.text(
        x, y, s, fontproperties=fp(size, bold), color=color,
        ha=ha, va=va, linespacing=linespacing, rotation=rotation,
        bbox=bbox, zorder=zorder,
    )


def tag(x, y, text_, fg, face, edge):
    p = FancyBboxPatch(
        (x, y), 4.8, 2.0, boxstyle="round,pad=0.0,rounding_size=0.8",
        linewidth=1.0, edgecolor=edge, facecolor=face, zorder=3,
    )
    ax.add_patch(p)
    text(x + 2.4, y + 1.0, text_, size=8.2, bold=True, color=fg,
         ha="center", va="center", zorder=5)


def arrow(x1, y1, x2, y2, label=None, label_xy=None):
    arr = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>", mutation_scale=13, linewidth=1.5,
        color=ARROW, shrinkA=0, shrinkB=0, zorder=2,
    )
    ax.add_patch(arr)
    if label:
        lx, ly = label_xy if label_xy else ((x1 + x2) / 2, y1 + 2.0)
        ax.text(
            lx, ly, label, fontproperties=fp(7.4), color="#37474F",
            ha="center", va="bottom",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white",
                      edgecolor="none", alpha=0.95),
            zorder=6,
        )

# Title
text(50, 99.0, "Fe–H 混合位错：10 个角度的程序流水", size=23, bold=True,
     ha="center", va="top")
text(50, 94.7, "流程草案 v1  ·  10 个角度  ·  单核 LAMMPS  ·  Slurm 作业数组",
     size=11.5, color=GRAY, ha="center", va="top")

# Inputs
box(3.5, 80.5, 15, 11.0, INPUT_F, INPUT_E)
text(4.5, 90.6, "输入", size=12.5, bold=True)
text(4.5, 88.0,
     "angles.csv  (10 角度)\nCij_100_010_001.txt\nPotentialB_Mod3_H3.fs\nreference energies",
     size=8.6, linespacing=1.35)

# Environment strip
box(23.5, 80.5, 75, 11.0, ENV_F, ENV_E, lw=1.2)
text(24.8, 90.6, "范围与环境", size=12.5, bold=True)
text(24.8, 88.0,
     "10 angles: u<u>_v<v> IDs    |    −90° ≤ θ < 90°    |    z ≈ 2 nm    |    x/y ≈ 140 Å\n"
     "LAMMPS: /public/software/lammps-2Aug2023-openmpi  (lmp_mpi)\n"
     "Slurm: -p batch -q batch  ·  单核任务  ·  job array  ·  logs/  ·  H 阶段 bash/awk（无 Python）  |  WinSCP 本地/超算",
     size=9.0, color="#37474F", linespacing=1.45)

# Stage 1
x, y, w, h = 3.5, 56.0, 15.0, 21.0
box(x, y, w, h, GREEN_F, GREEN_E)
text(x + 0.9, y + h - 1.8, "① 生成算例", size=12.5, bold=True)
tag(x + w - 5.2, y + h - 2.7, "本地", WHITE, "#C8E6C9", "#66BB6A")
text(x + 0.9, y + h - 4.6,
     "geometry.py\nrotate_cij.py → Cij_<id>\nmake_cases.py\nAtomsk mixed → model.lmp\n输出 baseline/  withH/",
     size=9.3, linespacing=1.45)

# Stage 2
x2 = 23.5
box(x2, y, w, h, ORANGE_F, ORANGE_E)
text(x2 + 0.9, y + h - 1.8, "② 无氢基线", size=12.5, bold=True)
tag(x2 + w - 5.2, y + h - 2.7, "超算", WHITE, "#FFE0B2", "#FB8C00")
text(x2 + 0.9, y + h - 4.6,
     "读取 model.lmp\nLAMMPS：切割 R=60\n固定壳层 50–60\nminimize_noH.in\n输出 relaxed0_ref.data\nEdis.json / log",
     size=9.3, linespacing=1.42)

# Stage 3
x3 = 43.5
box(x3, y, w, h, BLUE_F, BLUE_E)
text(x3 + 0.9, y + h - 1.8, "③ 找 H 位点", size=12.5, bold=True)
tag(x3 + w - 5.2, y + h - 2.7, "本地", WHITE, "#BBDEFB", "#1976D2")
text(x3 + 0.9, y + h - 4.6,
     "读 relaxed0_ref.data\ncheck_cases.py\nfind_sites.py\nT/O；r ≤ 6 Å；按 pz 去重\nsplit_sites.py\n输出 sites.csv / tasklist",
     size=9.3, linespacing=1.42)

# Stage 4
x4 = 63.5
box(x4, y, w, h, RED_F, RED_E)
text(x4 + 0.9, y + h - 1.8, "④ 加氢批量", size=12.5, bold=True)
tag(x4 + w - 5.2, y + h - 2.7, "超算", WHITE, "#FFCDD2", "#D32F2F")
text(x4 + 0.9, y + h - 4.6,
     "读 relaxed0_ref.data\nrun_chunk.sh（单核）\n插入 1 H → minimize\n不执行 build / Atomsk / Cij\n纯 bash/awk，无 Python\n输出 results/chunk_*.csv",
     size=9.3, linespacing=1.42)

# Stage 5
x5 = 83.5
box(x5, y, w, h, PURPLE_F, PURPLE_E)
text(x5 + 0.9, y + h - 1.8, "⑤ 汇总 / 出图", size=12.5, bold=True)
tag(x5 + w - 5.2, y + h - 2.7, "本地", WHITE, "#E1BEE7", "#8E24AA")
text(x5 + 0.9, y + h - 4.6,
     "下载 results\ncollect_max.py\n每个角度取 Eb_max\nanalysis/summary_max.csv\nplot_max_vs_theta.py\n10 点散点图",
     size=9.3, linespacing=1.42)

# Input -> stage 1
arrow(11, 80.5, 11, 77.2)

# Inter-stage arrows
arrow(18.7, 66.5, 23.3, 66.5, "↑ model.lmp", (21.0, 68.0))
arrow(38.7, 66.5, 43.3, 66.5, "↓ relaxed data", (41.0, 68.0))
arrow(58.7, 66.5, 63.3, 66.5, "↑ sites/chunks", (61.0, 68.0))
arrow(78.7, 66.5, 83.3, 66.5, "↓ results", (81.0, 68.0))

# Bottom notes
by, bh = 32.0, 16.5
box(3.5, by, 45.0, bh, "#FFFFFF", "#90A4AE", lw=1.3)
text(4.7, by + bh - 2.0, "关键协议", size=12.5, bold=True)
text(4.7, by + bh - 5.0,
     "• find_sites 与 H 都读取同一份 relaxed0_ref.data。\n"
     "• H 阶段不重建模型：不执行 build.in / Atomsk / Cij。\n"
     "• initial_cut.data 仅作旧协议对照，不在主流程。\n"
     "• z 按最短周期取整数层（目标 ≈2 nm），x/y 目标 ≈140 Å。",
     size=9.2, linespacing=1.5)

box(51.5, by, 45.0, bh, "#FFFFFF", "#90A4AE", lw=1.3)
text(52.7, by + bh - 2.0, "超算与验证", size=12.5, bold=True)
text(52.7, by + bh - 5.0,
     "• Slurm：-p batch -q batch；单核任务，不跨节点 MPI。\n"
     "• H 阶段用 bash/awk，无 Python；日志写到 hpc/logs/。\n"
     "• 先验证：Cij 90° 还原；u0_v-1 / u1_v0 / u2_v1 试跑。\n"
     "• 检查 Edis、位点数；最终画 max Eb vs θ（10 点）。",
     size=9.2, linespacing=1.5)

# Footer
ax.plot([3.5, 96.5], [29.0, 29.0], color="#CFD8DC", linewidth=1.0, zorder=1)
text(50, 27.5,
     "建议试跑顺序：  u0_v-1（−90° 刃）  →  u1_v0（0° 螺）  →  u2_v1（35.26° 混合）  →  全量 10 角度",
     size=10.2, color=GRAY, ha="center", va="center")

fig.savefig(OUT / "pipeline.png", dpi=180, bbox_inches="tight", facecolor=fig.get_facecolor())
fig.savefig(OUT / "pipeline.svg", bbox_inches="tight", facecolor=fig.get_facecolor())
plt.close(fig)
print(OUT / "pipeline.png")
print(OUT / "pipeline.svg")
