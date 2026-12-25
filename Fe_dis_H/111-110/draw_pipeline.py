"""
draw_pipeline.py —— 画流程图（分子静力学：位错中 H 的结合能）

输出：pipeline.png / pipeline.pdf（本目录）
运行：python draw_pipeline.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

HERE = Path(__file__).resolve().parent
OUT_PNG = HERE / "pipeline.png"
OUT_PDF = HERE / "pipeline.pdf"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Microsoft YaHei", "SimHei", "DejaVu Sans"],
    "mathtext.fontset": "dejavusans",
    "axes.unicode_minus": False,
    "figure.facecolor": "white",
})

W, H = 13.33, 7.5
fig = plt.figure(figsize=(W, H), dpi=220)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(0, H)
ax.axis("off")

C_HEAD, C_BODY, C_SMALL = "#1a1a1a", "#222222", "#6b6b6b"
C_BLUE = "#2471a3"


def stage(x0, title, color, light, lines):
    ax.add_patch(FancyBboxPatch((x0, 5.55), 2.95, 0.64,
                                boxstyle="round,pad=0,rounding_size=0.10",
                                facecolor=color, edgecolor=color, lw=1.0, zorder=2))
    ax.text(x0 + 1.475, 5.87, title, ha="center", va="center",
            fontsize=11.5, fontweight="bold", color="white", zorder=3)
    ax.add_patch(FancyBboxPatch((x0, 1.55), 2.95, 3.87,
                                boxstyle="round,pad=0,rounding_size=0.12",
                                facecolor=light, edgecolor=color, lw=1.3, zorder=1))
    y = 5.16
    for text, size, weight, col in lines:
        ax.text(x0 + 0.14, y, text, ha="left", va="top",
                fontsize=size, fontweight=weight, color=col, zorder=3)
        y -= 0.255 if size <= 9.2 else (0.30 if weight != "bold" else 0.34)


ax.text(W / 2, 7.10, "位错插氢流水线",
        ha="center", va="center", fontsize=19, fontweight="bold", color="#111")
x0s = [0.24, 3.49, 6.74, 9.99]

stage(x0s[0], "① 参考能量", "#E59866", "#FEF5EE", [
    ("完美 Fe（无 H）", 9.8, "normal", C_BODY),
    ("  →  E_bulk", 9.8, "normal", C_BLUE),
    ("完美 Fe + 1 个 H", 9.8, "normal", C_BODY),
    ("  →  E_bulk+H", 9.8, "normal", C_BLUE),
    ("位错模型（无 H，0 K 弛豫）", 9.8, "normal", C_BODY),
    ("  →  E_dis", 9.8, "normal", C_BLUE),


])

stage(x0s[1], "② 找候选位点", "#5DADE2", "#EBF5FB", [
    ("输入：无氢弛豫的位错构型", 9.8, "normal", C_BODY),
    ("Voronoi 剖分（Taketomi 2008）", 9.8, "bold", C_HEAD),
    ("T 位 = 多面体顶点", 9.2, "normal", C_BODY),
    ("O 位 = 四边形面心", 9.2, "normal", C_BODY),
    ("按最近 Fe 距离筛选；z 方向周期去重", 9.2, "normal", C_BODY),
    ("芯区：全部枚举", 9.2, "normal", C_BODY),
    ("远场：位点过多时按 (r, θ) 网格分层抽样", 9.0, "normal", C_BODY),
])

stage(x0s[2], "③ 逐点插 H + 最小化", "#58D68D", "#E9F7EF", [
    ("每个位点放 1 个 H", 9.8, "normal", C_BODY),
    ("0 K 最小化", 9.8, "bold", C_HEAD),

    ("多任务并行计算", 9.8, "bold", C_HEAD),
    ("按核心算力分配位点", 9.2, "normal", C_BODY),
    ("每点输出：能量 + H 终态位置", 9.2, "normal", C_BODY),
])

stage(x0s[3], "④ 结果与分析", "#AF7AC5", "#F5EEF8", [
    ("E_b = (E_bulk+H − E_bulk)", 9.8, "normal", C_BODY),
    ("　　 − (E_dis+H − E_dis)", 9.8, "normal", C_BODY),
    ("Eb > 0：H 在该位点比体相更稳定", 9.2, "normal", C_BLUE),
    ("结合能：Eb、r_final、状态", 9.8, "bold", C_HEAD),
    ("r_final = 弛豫后 H 到芯的距离", 9.2, "normal", C_BODY),
    ("合并校验（缺漏 / 坐标 / 状态）", 9.2, "normal", C_BODY),
    ("图：投影图 + Eb–r 散点图", 9.8, "bold", C_HEAD),
    ("投影图用 H 终态位置", 9.2, "normal", C_BODY),
    ("散点图横坐标用 r_final", 9.2, "normal", C_BODY),
])

# arrows between stages
for i in range(3):
    xa = x0s[i] + 2.97
    xb = x0s[i + 1] - 0.02
    ax.add_patch(FancyArrowPatch((xa, 3.35), (xb, 3.35),
                                 arrowstyle="-|>", mutation_scale=20,
                                 lw=2.4, color="#444444", zorder=4))

ax.text(W / 2, 0.62,
        "势：Fe–H 势（type 1 = Fe，type 2 = H，type 3 = 固定壳层）",
        ha="center", va="center", fontsize=8.8, color="#777")

fig.savefig(OUT_PNG, dpi=220, facecolor="white")
fig.savefig(OUT_PDF, facecolor="white")
print("saved", OUT_PNG, OUT_PDF)
