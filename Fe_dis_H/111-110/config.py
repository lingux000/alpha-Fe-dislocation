"""
config.py —— 本算例的全局参数。

换位错 / 换算例时只需要改这个文件；各脚本都从这里读参数，不再各自写死数字。
"""

from pathlib import Path

# ------------------------- 算例标识 / 路径 -------------------------
CASE = "111-110"
TITLE = "Edge {11\u03040}<111>/2"     # 画图标题（1̄10 带横杠）
BASE = Path(__file__).resolve().parent

LMP = r"C:\Users\32805\AppData\Local\LAMMPS 30Sep2026-MSMPI\bin\lmp.exe"
MPI = r"D:\Program Files\MPI\Bin\mpiexec.exe"
NPROC = 8          # run_batch.py 单独跑时每个位点用的 MPI 进程数

# ------------------------- 结构 / 能量 -------------------------
CORE_X, CORE_Y = 175.578489, 175.673363   # 位错芯在 x-y 平面的位置（build.in 的 xdis/ydis）
EBULK = -8025.96461068633                 # Fe_base（2000 Fe）
E_BULK_H = -8028.04249061087              # Fe_base_H（2000 Fe + 1 H）
EDIS = -169662.103503057                  # log_baseline.lammps（无氢位错模型）

# ------------------------- 找位点（find_sites_grid.py）-------------------------
R_FIND = 16.0          # 最远找位点
R_CLUSTER = 26.0       # 参与 Voronoi 的 Fe 范围（R_FIND + 10）
R_INNER = 8.0          # 这个半径以内全保留
RING_WIDTH = 1.0       # 远场径向分辨率（Å）
SECTOR_ANGLE = 12.0    # 远场角向分辨率（度）

# ------------------------- 并行（prepare_parallel.py）-------------------------
JOB_DIR = "parallel12"     # 任务目录名（每个任务一个单核进程）
JOBS = 12                  # 任务总数
P_JOBS = 4                 # 前几个是 P 核任务
WEIGHT_P = 5               # P 核任务权重（分到的位点数 ∝ 权重）
WEIGHT_E = 2               # E 核任务权重
P_CPUS = (0, 2, 4, 6)      # P 核任务绑定的逻辑 CPU
E_CPUS = tuple(range(8, 16))   # E 核任务绑定的逻辑 CPU

# ------------------------- 画图 -------------------------
PLOT_RADIUS = 18.0         # 平面图画到离芯多少 Å
SCATTER_PNG = f"eb_scatter_{CASE}.png"
LANDSCAPE_PNG = f"eb_landscape_{CASE}.png"
