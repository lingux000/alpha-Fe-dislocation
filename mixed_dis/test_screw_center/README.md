# 纯螺位错芯位置修正测试（单独测试，不影响 16 角度生产数据）

## 测试目的

验证上次“15 周问题纠正”的结论：**坐标轴写法保持不变**，只把位错芯偏移从

```text
xdis = xbox/2 + px*0.005
ydis = ybox/2 + py*0.005
```

改为

```text
xdis = xbox/2 - px*0.005
ydis = ybox/2 - py*0.005
```

即保持我们的坐标轴 `x=[-1-12], y=[1-10], z=[111]` 不变，只修正芯偏移的符号/物理方向，
使芯位置与导师 `111screw` 的 `+0.005`（在导师坐标系 `x=[11-2], y=[-110], z=[111]` 中）等价。

本目录是一个完全独立的小工程，共用同一套流程、模板和势函数；`test_screw_center/` 之外的生产数据没有改动。

## 测试算例

- case id：`screw_center_neg`
- 位错：纯螺，`b = a0/2 [111]`，`θ = 0°`，`u=1, v=0`
- 坐标轴：`x=[-1-12], y=[1-10], z=[111]`
- 盒子：`xcell=21, ycell=35, zcell=8`，盒子 `146.87 × 141.33 × 19.78 Å`
- 圆柱：自由区半径 50 Å，固定壳 50–60 Å（与生产一致）
- 芯位：`xdis=73.4023245, ydis=70.6448797`（`-0.005` 偏移）
- 与上次修正后的 `ours_z8_shiftneg` 模型逐原子对比，最大坐标差 `3e-12 Å`，视为同一结构。

## 当前本地已完成

```text
angles.csv
baseline/screw_center_neg/
  geometry.in              # 芯偏移已改为 -0.005
  build.in                 # 仍使用 mixed 模式；bx=by=0, bz=b
  Cij_screw_center_neg.txt # 用原坐标轴旋转得到的 Cij
  case.json
  model.lmp                # 本地 Atomsk 生成，35280 atoms
  init.in, load_model.in, main_noH.in, minimize_noH.in
withH/screw_center_neg/
  chunks/                  # 待 baseline 回来、find_sites 后生成
  results/                 # 待 HPC H 计算
common/                    # 同一套 tools/templates/potential
hpc/                       # baseline.slurm（array=0-0）、h_sites.slurm、run_chunk.sh、env.sh
analysis/                  # check_symmetry.py 与 landscape/散点绘图脚本
reference/energies.json    # 沿用已重算的体相参考能量
```

本地只生成了 `model.lmp` 和输入，**没有在本地跑无氢 baseline 或 H 弛豫**。
正式 `relaxed0_ref.data`、`Edis.txt` 必须在超算上运行 `baseline.slurm` 生成。

### 本地预检（仅诊断，不作为正式结果）

用上次同结构（`D:\dsh-workspace\_zthick\baseline\ours_z8_shiftneg`）的本地弛豫结构和
`find_sites.py` 做了一次只读预检，用来判断这次修正的方向是否符合预期：

| 结构                          | 芯部最近 Fe 距离 (Å，各 2 个) | Fe 2D 三重对称误差均值 | H 位点数 (T/O) | H 位点 2D 误差均值 | H 位点 3D 误差均值 |
| ----------------------------- | -----------------------------: | ---------------------: | -------------: | -----------------: | -----------------: |
| 修正后 `-0.005`             |          2.398 / 2.468 / 2.494 |              0.0186 Å |   222 (151/71) |          0.0606 Å |          0.1911 Å |
| 旧生产 `+0.005`             |          2.400 / 2.426 / 2.546 |              0.0354 Å |   221 (151/70) |          0.0762 Å |          0.1227 Å |
| 导师 `111screw`（上次对照） |          2.398 / 2.468 / 2.494 |              0.0186 Å |       223 (—) |          0.0620 Å |          0.1921 Å |

预期效果：芯部近邻距离、Fe 2D 三重对称误差、H 位点数/2D 对称性都与导师对齐；
但 H 位点集的 **3D 轨道闭合误差仍不严格**（0.19 Å 量级），这是 `find_sites` 取点本身的问题，
不是本次芯位置修正能解决的。本次测试的 H 结果可以用来确认这一点，以及检查等价位点 Eb 是否一致。

## 超算流程（沿用上周）

### 1. 上传并跑无氢 baseline

把整个 `test_screw_center/` 上传到超算（保持目录结构）。在超算 `test_screw_center/hpc/` 下：

```bash
mkdir -p logs
sbatch baseline.slurm
```

`baseline.slurm` 的数组只有 `0-0`，对应 `angles.csv` 中唯一的 `screw_center_neg`。
完成后应得到：

```text
baseline/screw_center_neg/Edis.txt
baseline/screw_center_neg/relaxed0_ref.data
baseline/screw_center_neg/relaxed0_ref.dump
baseline/screw_center_neg/log.lammps
```

### 2. 下载 baseline，本地取点并检查

把上面的 `Edis.txt`、`relaxed0_ref.data`、`relaxed0_ref.dump`、`log.lammps` 下载回本地同一路径：

```powershell
cd C:\Users\32805\Desktop\Fe_H\MS\mixed_dis\test_screw_center
python common\tools\check_cases.py --stage baseline
python common\tools\find_sites.py --angle screw_center_neg
python analysis\check_symmetry.py --angle screw_center_neg
```

预期：`sites.csv` 约 222 个位点（T≈151，O≈71）；`check_symmetry.py` 输出
“nearest Fe column”距离约 0.06 Å、Fe 2D 误差约 0.0186 Å、H 3D 误差约 0.19 Å。

### 3. 先跑 H 小样本，再跑全量

小样本（前 5 个位点，1 个 chunk）：

```powershell
python common\tools\split_sites.py --chunk-size 5 --limit-per-angle 5
```

把更新后的 `withH/screw_center_neg/sites.csv`、`withH/screw_center_neg/chunks/`、`hpc/tasklist.csv`、
`hpc/submit_h.sh` 上传到超算对应位置，在超算 `hpc/`：

```bash
bash submit_h.sh        # 或 sbatch --array=0-0 h_sites.slurm
```

下载 `withH/screw_center_neg/results/chunk_*.csv` 到本地，确认表头为：

```text
angle,kind,idx,x,y,z,E_dis_H,status,x_H,y_H,z_H
```

确认小样本成功后，全量（约 222 点，`chunk-size=20` 约 12 块）：

```powershell
python common\tools\split_sites.py --chunk-size 20
```

上传 `withH/.../sites.csv`、`chunks/`、`hpc/tasklist.csv`、`hpc/submit_h.sh`，超算：

```bash
bash submit_h.sh
```

### 4. 下载全量结果，本地汇总

下载 `withH/screw_center_neg/results/chunk_*.csv`（和 `hpc/logs/`）到本地，然后：

```powershell
cd C:\Users\32805\Desktop\Fe_H\MS\mixed_dis\test_screw_center
python common\tools\collect_max.py
python analysis\check_symmetry.py --angle screw_center_neg
python analysis\plot_eb_landscape_mixed.py --angles screw_center_neg
python analysis\plot_max_vs_theta.py
```

`check_symmetry.py` 在有 `all_results.csv` 后会额外输出三重螺旋等价位点的 Eb 差
（mean/max）。`plot_max_vs_theta.py` 只有一个点，仅用于检查流程；主要看 landscape 和 Eb 差。

## 重要约定

- 本目录是独立测试；不要修改或覆盖 `mixed_dis/` 根目录下的 16 角度生产数据；
- `baseline` 的 `relaxed0_ref.data` 必须用超算 `baseline.slurm` 生成，不能用本地试跑数据；
- H 阶段的 `x,y,z` 只是插氢前位点，汇总/画图只用 `x_H,y_H,z_H`；
- HPC 上 H 批量只用 `bash/awk/sed` 和 `hpc/run_chunk.sh`，不依赖 Python/Atomsk/numpy。
