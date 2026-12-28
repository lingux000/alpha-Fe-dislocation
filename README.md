# α-Fe 混合位错氢俘获计算

变更原因和验证记录见 [CHANGELOG.md](CHANGELOG.md)。

本仓库的 `mixed_dis/` 是 BCC Fe 中混合位错（刃/螺分量连续变化）下氢俘获能的角度扫描流程。
根目录其他 `Fe_*` 目录是历史算例，不属于本 README 描述的流程。

计算目标：对每个位错角度、每个候选 H 位点，计算 H 结合能

```text
Eb = (E_bulk+H - E_bulk) - (E_dis+H - E_dis)
```

`Eb > 0` 表示 H 更倾向位错芯，`Eb < 0` 表示更倾向体相。

## 1. 环境与依赖

本地分析（Anaconda 外）使用：

```text
Python 3.14
numpy 2.4.0
scipy 1.18.1
matplotlib 3.11.2
```

DXA 和差分位移图（DDM）使用 `D:\anaconda\python.exe`（Anaconda base，Python 3.13.18）：

```text
ovito 3.17.2
PySide6-Essentials 6.12.1
shiboken6 6.12.1
traits 7.3.0
numpy 2.4.0
scipy 1.18.1
matplotlib 3.11.2
atomman 1.5.4
```

OVITO Python 包版本与 `D:\Program Files\OVITO Basic` 的 GUI 一致（3.17.2）。
DXA 自动化固定读 `baseline/<id>/relaxed0_ref.data`（与加氢模板 `load_relaxed.in` 的文件一致），
不使用 `.dump`。

Anaconda base 的 numpy 已与本地分析同步为 2.4.0（本机用 pip wheel 2.4.0；
conda 的 2.4.0 构建在当前 MKL 下 `import numpy` 会崩，`conda list` 可能仍显示旧版）。
atomman 1.5.4 仍调用 matplotlib 3.11 已移除的 `matplotlib.cm.get_cmap`，
该兼容处理写在 DDM 脚本内，不修改已安装的 atomman。

其他依赖：

- 本地生成 `model.lmp`：LAMMPS（通过 `shell atomsk` 调 Atomsk）和 PATH 中的 `atomsk`；
- 超算：Slurm、LAMMPS `lmp_mpi`（`hpc/env.sh` 中的 `lammps-2Aug2023-openmpi` 环境）；
- 势函数已随仓库提供：`common/potential/PotentialB_Mod3_H3.fs`。

## 2. 目录结构

```text
mixed_dis/
├─ angles.csv                         # 16 个角度：id,u,v,theta
├─ common/
│  ├─ elastic/Cij_100_010_001.txt     # 基础立方弹性张量
│  ├─ potential/PotentialB_Mod3_H3.fs # Fe-H 势函数
│  ├─ templates/                      # LAMMPS 模板
│  └─ tools/
│     ├─ geometry.py                  # 角度 -> 坐标轴/盒子/芯位
│     ├─ make_models.py               # 本地生成 model.lmp
│     ├─ run_dxa_export.py            # OVITO DXA -> 位错表 CSV
│     ├─ update_core_from_dxa.py      # 位错表 -> xc/yc
│     ├─ find_sites.py                # Voronoi 找 T/O 间隙位
│     ├─ split_sites.py               # sites -> chunks + tasklist
│     ├─ collect_max.py               # 结果 -> summary_max/all_results
│     ├─ build_reference_energies.py  # Ebulk.txt -> energies.json
│     └─ check_cases.py               # 输入/基线/位点体检
├─ baseline/<id>/                     # 固定输入：geometry.in, case.json, Cij, *.in
├─ withH/<id>/                        # 运行时生成：sites.csv, chunks, results, scratch
├─ reference/
│  ├─ Fe_base/, Fe_base_H/            # 2000 原子体相参考输入
│  ├─ energies.json                   # Ebulk, Ebulk_H（固定参考能量）
│  └─ README.md
├─ hpc/
│  ├─ baseline.slurm                  # 16 角度数组作业
│  ├─ reference.slurm                 # 体相参考能量
│  ├─ h_sites.slurm, run_chunk.sh     # H 批量
│  └─ env.sh
├─ analysis/
│  ├─ scripts/                        # 汇总/绘图代码（含 plot_ddm_mixed.py）
│  ├─ reference/                      # 固定参考表（如滑移面方向）
│  ├─ results/                        # CSV/NPZ 输出（不入库，含 ddm/）
│  └─ figures/                        # PNG 输出（不入库，含 ddm/）
└─ docs/                              # 本地文档，不入库
```

本地保留但不入库的脚本：`common/tools/make_cases.py`、`rotate_cij.py`、`run_site.py`、
`export_geometry.py`。测试目录 `screw_center_test` 位于仓库外，也不入库。

## 3. 固定输入与生成物

**随仓库提供（固定基础）**

- `angles.csv`、`baseline/<id>/{geometry.in,case.json,Cij_*.txt,build.in,init.in,load_model.in,main_noH.in,minimize_noH.in}`；
- `common/elastic/Cij_100_010_001.txt`、`common/templates/*`、`common/potential/*.fs`；
- `reference/Fe_base`、`reference/Fe_base_H` 的输入，`reference/energies.json`；
- `analysis/reference/slip_plane_16_reduced_vectors.csv`。

**由流程生成（不入库）**

- `baseline/<id>/model.lmp`、`relaxed0_ref.data`、`relaxed0_ref.dump`、`Edis.txt`、`log.lammps`；
- `withH/<id>/sites.csv`、`chunks/`、`results/`、`scratch/`；
- `analysis/results/`、`analysis/figures/`、`analysis/results/dxa/`、`analysis/results/ddm/`、`analysis/figures/ddm/`；
- `hpc/tasklist.csv`、`hpc/submit_h.sh`、`hpc/logs/`。

## 4. 完整复现流程

以下命令默认在 `mixed_dis/` 下执行。

### 4.1 生成模型

若仓库里还没有 `baseline/<id>/model.lmp`：

```powershell
python common/tools/make_models.py --force
```

`make_models.py` 读 `angles.csv`，在每个 `baseline/<id>/` 用 `make_model.in` 调 LAMMPS/Atomsk 生成
`model.lmp`，并检查盒子尺寸。可通过环境变量 `LMP_EXE` 指定本地 LAMMPS 可执行文件；Atomsk 需在 PATH 中。

### 4.2 体相参考能量（仅在需要重算时）

把 `reference/Fe_base`、`reference/Fe_base_H`、`hpc/reference.slurm` 上传超算：

```bash
cd hpc
sbatch reference.slurm
```

下载 `reference/Fe_base/Ebulk.txt`、`reference/Fe_base_H/Ebulk_H.txt`，本地执行：

```powershell
python common/tools/build_reference_energies.py
```

它会写入 `reference/energies.json`（`EBULK`、`EBULK_H`、`status=cluster_recomputed`）。
这一步需要在超算上用与 baseline/H 相同的 LAMMPS 环境，避免本地/超算 numpy 差异。

### 4.3 无氢 baseline

把 `angles.csv`、`common/potential/`、`common/templates/`、`baseline/`、`hpc/` 上传到超算
`mixed_dis/` 下（`baseline/` 至少包含新生成的 `model.lmp` 和所有 `*.in`）：

```bash
cd hpc
mkdir -p logs
sbatch baseline.slurm        # 数组 0-15，对应 angles.csv 行顺序
```

完成后把每个角度的 `relaxed0_ref.data`、`relaxed0_ref.dump`、`Edis.txt`、`log.lammps`
下载回本地 `baseline/<id>/`。

### 4.4 DXA 定位位错芯

```powershell
# 1) OVITO Python 跑 DXA，写出与 OVITO 表格同列的 CSV
& "D:\anaconda\python.exe" common/tools/run_dxa_export.py --root . --angle u0_v-1

# 2) 从表格 Head/Tail 顶点取 XY 平均，四位小数写入 case.json 的 xc/yc
python common/tools/update_core_from_dxa.py --root . --angle u0_v-1 --table analysis\results\dxa\u0_v-1_dxa.csv

# 3) 以 xc/yc 为芯心找位点
python common/tools/find_sites.py --angle u0_v-1
```

所有角度可循环执行（PowerShell）：

```powershell
$ids = Import-Csv angles.csv | ForEach-Object { $_.id }
foreach ($id in $ids) {
  & "D:\anaconda\python.exe" common/tools/run_dxa_export.py --root . --angle $id
  python common/tools/update_core_from_dxa.py --root . --angle $id --table "analysis\results\dxa\${id}_dxa.csv"
  python common/tools/find_sites.py --angle $id
}
```

DXA 当前参数与 GUI 一致：BCC，DXA 1.0（OVITO 3.17.2），trial circuit length 14，
circuit stretchability 9，line smoothing 1，line coarsening 2.5，defect mesh smoothing 8。
`xc/yc` 取 Head/Tail 顶点 XY 的平均值并保留 4 位小数。

### 4.5 拆分成 H 任务

```powershell
python common/tools/split_sites.py --chunk-size 20
```

生成：

```text
hpc/tasklist.csv             # angle,n_sites,chunk_file,result_file
hpc/submit_h.sh
withH/<id>/chunks/chunk_*.csv
```

常用选项：`--angles u1_v0,u2_v1` 只处理指定角度；`--limit-per-angle 5` 做小样本；
`--root <path>` 指定项目根。

### 4.6 超算跑 H 批量

上传：

```text
withH/<id>/sites.csv
withH/<id>/chunks/
hpc/tasklist.csv
hpc/submit_h.sh
hpc/run_chunk.sh
```

超算上先清理旧结果再提交：

```bash
cd hpc
rm -rf ../withH/*/results ../withH/*/scratch
mkdir -p logs
bash submit_h.sh
```

每个数组任务按 `tasklist.csv` 顺序处理一个最多 `chunk-size` 个位点的 chunk；单核，
不跨节点 MPI。结果表头：

```text
angle,kind,idx,x,y,z,E_dis_H,status,x_H,y_H,z_H
```

`x,y,z` 是插氢前候选位点，仅溯源；`x_H,y_H,z_H` 是弛豫后的 H 最终坐标；`E_dis_H` 是
弛豫后的总势能。`run_chunk.sh` 默认成功位点删除对应 scratch，临时 `scratch/task_*` 与空的
`scratch/` 也会在结束时清理；`KEEP_SCRATCH=1` 可保留失败/全部现场用于调试。

### 4.7 本地汇总与画图

下载 `withH/<id>/results/chunk_*.csv` 后：

```powershell
python common/tools/collect_max.py
```

输出 `analysis/results/summary_max.csv` 和 `analysis/results/all_results.csv`；`r_final`
按 `case.json` 的 `xc/yc` 计算，`Eb` 按上面的公式计算。

```powershell
python analysis/scripts/plot_eb_landscape_mixed.py
python analysis/scripts/make_landscape_contact.py
python analysis/scripts/plot_max_vs_theta.py
python analysis/scripts/plot_all_sites_eb.py
```

输出：

```text
analysis/figures/eb_max_vs_theta.png
analysis/figures/fig_all_sites_vs_theta.png
analysis/figures/landscape_16angles_ppt.png
analysis/figures/landscapes/eb_landscape_<id>_allz.png
```

`plot_eb_landscape_mixed.py` 支持 `--angles`、`--radius`（默认 7 Å）、`--vmin`、`--vmax`。
圆图圆心取 `case.json` 的 `xc/yc`，Fe 原子为半透明底层，便于观察下方的 H 点。

### 4.8 体检

```powershell
python common/tools/check_cases.py --stage geometry
python common/tools/check_cases.py --stage baseline
python common/tools/check_cases.py --stage sites
```

注意：`baseline`/`sites` 阶段对缺失文件是跳过而非报错；`OK` 只表示现有文件没有查出矛盾。

### 4.9 差分位移图（DDM）

用 Anaconda 的 atomman 计算并绘图：

```powershell
& "D:\anaconda\python.exe" analysis/scripts/plot_ddm_mixed.py
```

只画指定角度：

```powershell
& "D:\anaconda\python.exe" analysis/scripts/plot_ddm_mixed.py --angles u1_v0,u1_v1
```

计算约定：

- 读 `baseline/<id>/relaxed0_ref.data` 和 `case.json`；
- 由 `case.json` 的取向和周期直接生成完美 BCC 晶格（与 Atomsk 无位错模型一致），
  把弛豫原子匹配到最近完美格点；
- 用完美晶格的第一近邻（8 个，cutoff `0.9a0`）作为固定拓扑，`reference=1` 使用弛豫坐标；
- 完整 3D 差分位移 `d_ij = (x_j-x_i) - (X_j-X_i)` 由 atomman
  `DifferentialDisplacement` 计算；
- 绘图取完整 Burgers 矢量 `b=a0/2[111]` 的投影 `Δ_b = d_ij·b̂`，并按 `±b/2` 折叠；
- 默认完整周期投影 `zlim=(0,pz)`；使用 atomman
  `DifferentialDisplacement.plot` 风格，并设 `use0z=True`：原子按**完美参考晶格的 z**
  用连续 hsv 着色（同一理想层同色），不画 Layer 0/1/2 的离散图例；单图带连续色条
  `z (Å, perfect lattice)`，16 角度总览带共享归一化色条 `z / pz`；
- 红色十字标出初始位错插入位置 `xdis/ydis`（模型构建时 Atomsk 的插入点，
  带白边以便在任意颜色原子上可见），不是 DXA 得到的 `xc/yc`；绘图窗口仍以
  `xc/yc` 为中心。单图 legend 和总览右下角的 `Initial position` 图例对应这个红色十字；
- `--arrowscale 2` 只是绘图缩放：`|Δ_b|=b/2` 时最大箭头长度约为 `b`（2.47 Å，
  即最近邻间距），不改变 `dd.ddvectors` 或物理分量；
- 箭头沿投影面上的近邻连线方向，正负号由有序原子对 `(i→j)` 的 `Δ_b` 决定；
  反向对 `(j→i)` 给出同一根箭头，因此图上重叠显示；
- `Δ_b` 是相对位移沿 `b` 的分量，不是键长的增加/减少；`b` 反向时全图箭头反向；
- 使用 `--atomcolor` 时原子统一着色，不再画 z 色条；
- 绘图窗口圆心取 `case.json` 的 `xc/yc`，默认半径 6 Å。

输出：

```text
analysis/results/ddm/<id>_ddm.npz      # 窗口内的完整 3D ddvectors/arrowcenters/arrowuvectors、Δ_b、原子坐标
analysis/results/ddm_summary.csv
analysis/figures/ddm/ddm_<id>.png
analysis/figures/ddm_16angles.png      # 13.333×7.5 in、300 dpi、6×3 排版、按 θ 排序、右下角共享色条、无总标题
                                       # --angles 子集时输出 ddm_overview.png
```

`<id>_ddm.npz` 保留的是 `xc/yc` 半径 8 Å（`--radius 6` 再留 2 Å）内的箭头，
便于检查或二次绘图；其中 `delta_b` 是折叠前的原始投影分量，绘图时由 atomman
按 `±b/2` 折叠。默认 `atomcmap=hsv` + `use0z=True` 按完美层 z 着色；如需统一
淡色原子可加 `--atomcolor gray`，并可配合 `--atomsize`、`--arrowwidth` 调整可读性。

## 5. 脚本参数速查

| 脚本 | 主要参数 / 常量 |
|---|---|
| `geometry.py` | `A0=2.8553`，`LXY=140 Å`，`LZ_TARGET=20 Å`；芯位 `xdis=xbox/2-px*0.005`、`ydis=ybox/2-py*0.005` |
| `make_models.py` | `--force`；环境变量 `LMP_EXE`；需要 PATH 中有 `atomsk` |
| `run_dxa_export.py` | `--root`、`--angle`、`--reference`、`--out`；BCC/DXA 1.0，trial 14，stretch 9，smoothing 1，coarsening 2.5，defect mesh 8 |
| `update_core_from_dxa.py` | `--root`、`--angle`、`--table`、`--row`；取 Head/Tail XY 平均，4 位小数 |
| `find_sites.py` | `--root`、`--angle`、`--reference`、`--pz`、`--core-x`、`--core-y`、`--out`、`--r-find`（默认 6 Å）、`--r-cluster`（默认 16 Å） |
| `split_sites.py` | `--root`、`--chunk-size`（默认 20）、`--angles`、`--limit-per-angle` |
| `collect_max.py` | `--root` |
| `build_reference_energies.py` | `--root` |
| `check_cases.py` | `--root`、`--angle`、`--stage {geometry,baseline,sites,all}` |
| `plot_eb_landscape_mixed.py` | `--angles`、`--radius`（默认 7）、`--vmin`（默认 -0.6）、`--vmax`（默认 0.6） |
| `plot_max_vs_theta.py` | `--root` |
| `plot_ddm_mixed.py` | `--root`、`--angles`、`--radius`（默认 6）、`--arrowscale`（默认 2.0）、`--arrowwidth`（0.003）、`--atomsize`（0.25）、`--atomcmap`（hsv）、`--atomcolor`、`--dpi`（200）、`--overview-dpi`（300） |
| `run_chunk.sh` | 位置参数 `angle chunk_file result_file`；环境变量 `KEEP_SCRATCH`、`LMP_CMD` |
| `baseline.slurm` | `--array=0-15`；数组下标对应 `angles.csv` 行顺序 |

## 6. 约定与注意事项

- LAMMPS 原子类型：`type 1` 自由 Fe，`type 2` H，`type 3` 固定外壳 Fe；
- 圆柱：自由区半径 50 Å，固定壳 50–60 Å，60 Å 外删除；
- `find_sites`、DXA、H 阶段都读 `baseline/<id>/relaxed0_ref.data`；
- 不同角度 `xc/yc` 由 DXA 得到，不手工抄；未写 `xc/yc` 时 `find_sites` 会退回名义 `xdis/ydis`；
- 所有汇总/画图只用 `x_H,y_H,z_H`，不用插氢前坐标；
- DDM 脚本需用 `D:\anaconda\python.exe` 运行；它读 `relaxed0_ref.data` 和 `case.json`，不读 `model.lmp`/`.dump`；
- `docs/`、`withH/`、`analysis/results/`、`analysis/figures/`、`model.lmp` 等由 `.gitignore` 排除；
- `make_cases.py`、`rotate_cij.py` 本地保留用于新增角度/生成输入，但不在 GitHub 主流程中；
- 新增角度时先在本地用这两个脚本生成 `baseline/<id>/`，再上传 `model.lmp` 和输入；
- 本地与超算的 numpy/LAMMPS 环境可能不同，参考能量应以超算重算的 `energies.json` 为准。
