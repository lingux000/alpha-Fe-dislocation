# 111-110：1/2〈111〉刃位错中单 H 结合能（分子静力学）

本文件夹是 `Fe_dis_H\111-110` 的工作目录，完成一个算例的完整流程：
**无氢位错弛豫 → Voronoi 找 T/O 间隙位 → 逐位插 H 并最小化 → 算结合能 → 合并 → 出散点图/平面图**。

> **参数集中在 `config.py`**：位错芯坐标、Ebulk/Ebulk+H/Edis、找位点的 R_FIND/R_INNER/环宽/扇区、
> 并行任务数/权重/绑核、画图标题和输出名等都在那里改；其他脚本全部从它读取，
> 代码注释和 print 也不再写死本算例的名称或数字。

---

## 1. 方法

结合能定义（正 = 俘获有利）：

$$E_b(s)=\big(E_{\rm bulk+H}-E_{\rm bulk}\big)-\big(E_{\rm dis+H}(s)-E_{\rm dis}\big)$$

参考能量（同一套 Fe–H 势 `PotentialB_Mod3_H3.fs`，type 1=Fe、2=H、3=固定壳层 Fe）：

| 量 | 值 (eV) | 来源 |
|---|---|---|
| `EBULK` | −8025.96461068633 | `Fe_base`（2000 Fe 原子） |
| `E_BULK_H` | −8028.04249061087 | `Fe_base_H`（2001 原子，H 在 T 位） |
| `EDIS` | −169662.103503057 | `log_baseline.lammps`（无氢 111-110 弛豫终态） |

位错模型：`build.in` 用 atomsk 建 1/2〈111〉刃位错，`X=[111]`、`Y=[1-10]`、`Z=[11-2]`，
滑移面 (1-10)、线沿 Z，`a0=2.8553 Å`、`b=a0√3/2=2.4728 Å`、`ν=0.29`。
切去 r>150 Å 圆柱，r>140 Å 的壳层固定（type 3），x/y/z 周期。
弛豫后 42 473 个 Fe、盒子约 352.37 × 351.31 × 6.994 Å。
位错芯位置 `(CORE_X, CORE_Y) = (175.578489, 175.673363)`（`build.in` 里的 xdis/ydis）。

T/O 间隙位用 Taketomi 法（Voronoi）找：
- **T 位**：Voronoi 顶点，最近 Fe 距离 1.40–1.80 Å；
- **O 位**：4 顶点面中心，最近 Fe 距离 1.30–1.60 Å，该面对应两个 Fe 间距 2.5–3.2 Å；
- 同类去重：周期最小镜像距离 <0.3 Å 合并。

---

## 2. 位点表 `sites.csv`（find_sites_grid.py 生成）

`find_sites_vor.py` 是全 Voronoi 版本；现在用的是 `find_sites_grid.py`：
**芯区全枚举 + 远场按 (r, θ) 固定分辨率分层抽样**。

| 参数 | 值 | 含义 |
|---|---|---|
| `R_FIND` | 16.0 Å | 最远找位点 |
| `R_CLUSTER` | 26.0 Å | 参与 Voronoi 的 Fe 范围 |
| `R_INNER` | 8.0 Å | 以内全部保留 |
| `RING_WIDTH` | 1.0 Å | 远场径向分辨率（8 环） |
| `SECTOR_ANGLE` | 12.0° | 远场角向分辨率（30 扇区，T/O 分开） |

每个 (环, 扇区, kind) 格子里取离格心最近的一个候选点；`weight` 列记录该格内候选数
（要对整个远场求“全体位点平均 Eb”时应按 `weight` 加权；画 (x,y) 分布图不用加权）。

结果：**1539 个位点 = T 961（芯区 721 + 远场 240） + O 578（芯区 338 + 远场 240）**，
芯区 r≤8 Å 共 1059 个，远场 8<r≤16 Å 抽 480 个（约占远场候选 3275 的 15%）。

---

## 3. 计算流程

### 3.1 单点（simple）概念
每个位点做的事：读 `model.lmp` → 切圆柱、插 1 个 H（type 2）、固定壳层、
`run 0` + `minimize` → 写 `relaxed0.lmp`。

### 3.2 批量（`run_batch.py`）
1. 读本目录 `sites.csv`，跳过 `results.csv` 里已有的 `(kind, idx)`（断点续跑）；
2. 把这一行坐标填进 `minimize_template.in`（`create_atoms 2 single __X__ __Y__ __Z__ units box`）生成 `minimize.in`；
3. `mpiexec -n NPROC lmp -in main.in -log none`（**不写日志文件**）；
4. 从 stdout 读 `Energy initial, next-to-last, final` 的第三个数算 Eb；
5. 立刻从 `relaxed0.lmp` 读 type 2（H）的弛豫后坐标，算 `r_final = hypot(x_H-CORE_X, y_H-CORE_Y)`；
6. 追加到 `results.csv`。

`results.csv` 列：

```
kind,idx,x,y,z,r_core,nn_dist,E_dis_H,Eb,status,x_H,y_H,z_H,r_final
```

- `x,y,z,r_core`：**插氢前**的候选位点坐标和到芯距离；
- `x_H,y_H,z_H,r_final`：**弛豫后 H 的坐标**和到芯距离（画图用这个）。

### 3.3 并行（`prepare_parallel.py` + 启动脚本）
手工逐点用 8 进程（`mpiexec -n 8`）太慢；改成 12 个单核任务并行：

```powershell
python prepare_parallel.py --only-new        # 只分还没算的位点
# 生成 parallel12\job1..job12 和 start_parallel12.bat
```

- 4 个 P 核任务绑 CPU 0、2、4、6，8 个 E 核任务绑 CPU 8–15（i5-12500H，4P+8E）；
- 权重 **P:E = 5:2**：P 核快约 2.5 倍，所以 P 任务多分位点，保证 12 个任务同时结束；
- 每个任务目录里有自己的 `sites.csv`、`run_batch.py`（`WORK` 指自己、`NPROC="1"`）、输入和势文件；
- 现有 `start_all12.bat` 等价于脚本生成的 `start_parallel12.bat`（4P+8E、同样的 affinity）。

当前这批 1539 个点：P 任务各 215 个，E 任务 84–86 个，约 1.9 小时。

### 3.4 合并（`merge_results.py` / `merge.bat`）
按 `sites.csv` 逐行收集 `parallel12\job*\results.csv`，去重、校验坐标一致性，
写入主 `results.csv`，并报告缺失/失败数。

### 3.5 画图
```powershell
python plot_eb_scatter.py            # Eb vs r_final 散点（TIS/OIS，参考图风格）
python plot_eb_landscape.py --all-z  # 平面分布图（Fe 背景 + 位点颜色）
```
- 两个脚本都已使用弛豫后 H 的位置（`x_H,y_H,z_H,r_final`）；没有这些列的旧结果会自动退回 `r_core`；
- 平面图默认只画 z=周期中点 ±0.25 Å 的一层，要投全部 z 层加 `--all-z`；
- 平面图默认标题已改为 `Edge {1-10}<111>/2`，可用 `--title` 覆盖。

---

## 4. 当前结果摘要（1539 个点，全部 status=ok）

| 量 | 值 |
|---|---|
| Eb 范围 | **−0.140 ~ +0.415 eV** |
| `r_final` 与 `r_core` 差异 | 平均 0.30 Å，最大 1.74 Å；>0.5 Å 有 341 个，>1 Å 有 65 个 |
| 按 r_final 的 Eb 最大 | 0–4 Å: 0.415；4–8 Å: 0.414；8–12 Å: 0.407；12–16 Å: 0.068 |
| 位点数 | 1539（T 961 / O 578） |

按 r_final 分环统计：

| r_final (Å) | n | Eb 平均 | Eb 最小 | Eb 最大 |
|---|---|---|---|---|
| 0–2 | 70 | +0.364 | +0.326 | +0.415 |
| 2–4 | 207 | +0.192 | −0.092 | +0.415 |
| 4–6 | 339 | +0.144 | −0.140 | +0.414 |
| 6–8 | 442 | +0.094 | −0.128 | +0.411 |
| 8–10 | 137 | +0.074 | −0.110 | +0.407 |
| 10–12 | 113 | +0.026 | −0.091 | +0.401 |
| 12–14 | 120 | +0.008 | −0.077 | +0.068 |
| 14–16 | 110 | −0.000 | −0.067 | +0.059 |

**已知现象（待与老师确认，非程序错误）**：本模型中 1/2〈111〉{110} 刃位错的芯沿滑移面展宽
（无氢构型 y≈178 处有一排高能 Fe 原子，横跨 x≈171–180），滑移面上一长条都是深结合位（Eb≈0.4），
所以 0.415/0.34 eV 两条分支在散点图上一直平到 r≈10 Å；100-010 用同一套程序则随 r 下降。
已核对：无氢能量与 EDIS 完全一致；抽查深位点的 H 弛豫后仍在原位附近（r 变化 <0.7 Å），
不是 H 被吸回芯区。差异来源需对比老师用的弛豫构型和 Eb 的取法（H 自由/固定、r 用初态/终态）。

---

## 5. 文件清单

### 需要保留
| 文件 | 说明 |
|---|---|
| `PotentialB_Mod3_H3.fs` | Fe–H 势 |
| `init.in` / `build.in` / `main.in` / `minimize_template.in` | 建模与最小化输入（含占位符） |
| `Cij_111_1-10_11-2.txt` | 弹性常数（atomsk 用） |
| `relaxed0_ref.lmp` | 无氢弛豫参考构型 |
| `relaxed0.lmp` | 最后构型（平面图脚本用作 Fe 背景） |
| `log_baseline.lammps` | EDIS 来源 |
| `sites.csv` | 1539 个位点表 |
| `results.csv` | 最终结果（含 r_final） |
| **`config.py`** | **本算例全部可调参数（换位错只改这里）** |
| `find_sites_vor.py` / `find_sites_grid.py` | Voronoi 找位点 |
| `run_batch.py` / `prepare_parallel.py` / `start_all12.bat` / `merge_results.py` / `merge.bat` | 批量运行与合并 |
| `plot_eb_scatter.py` / `plot_eb_landscape.py` | 画图 |
| `eb_scatter_111-110.png` / `eb_landscape_111-110.png` | 成图 |

### 可以删除（约 193 MB）
| 路径 | 大小 | 原因 |
|---|---|---|
| `parallel12\` | 165 MB | 12 份任务副本，结果已并入主 `results.csv`；重跑时 `prepare_parallel.py --only-new` 会重建 |
| `_diag\` | 17.6 MB | 诊断用临时文件 |
| `T_site_log\`、`O_site_log\` | 2.4 MB | 旧版本日志；新版 `-log none` 不再生成 |
| `__pycache__\` | — | Python 缓存 |
| `model.lmp`、`relaxed00.lmp`、`minimize.in` | 7.6 MB | 中间文件，可由脚本重建 |
| `results_old_insertion.csv`、`results_before_rfinal.csv` | 0.2 MB | 旧版（用插入位点算 r）结果备份 |

---

## 6. 运行环境

- LAMMPS：`C:\Users\32805\AppData\Local\LAMMPS 30Sep2026-MSMPI\bin\lmp.exe`
- MPI：`D:\Program Files\MPI\Bin\mpiexec.exe`
- Python：**用 `C:\Python314\python.exe`**（装有 matplotlib / numpy / pandas / scipy）。
  在 Anaconda `(base)` 终端里 `python` 是 `D:\anaconda\python.exe`，没有 matplotlib。
- 路径不要含中文（LAMMPS 读势文件会失败）。

---

## 7. 一键复现顺序（新算例/重跑）

1. 按父目录 `README_迁移到其他位错.md` 建好输入文件，改好 `CORE_X/CORE_Y`、`EDIS`、路径；
2. `python find_sites_grid.py` → `sites.csv`（如改搜索范围，先改 `R_FIND/R_INNER/RING_WIDTH/SECTOR_ANGLE`）；
3. `python prepare_parallel.py --only-new` → 生成 `parallel12\` 与 `start_parallel12.bat`；
4. 双击启动脚本，等 12 个窗口都出现 `done`；
5. `python merge_results.py`（或双击 `merge.bat`）→ 合并校验；
6. `python plot_eb_scatter.py`、`python plot_eb_landscape.py --all-z`。

**注意事项**
- 改过 `sites.csv`（R_FIND 等）后，旧 `results.csv` 要改名/移走，否则 `(kind, idx)` 对不上会错误跳过；
- `100-010\batch_100-010` 的 2307 条结果还是旧格式（只有插入位点 `r_core`），
  已换上新的 `run_batch.py`，但需要重跑才能得到 `r_final`。
