# 超算运行

## 目录准备

将整个 `mixed_dis/` 上传到超算，保持目录结构。模型 `model.lmp` 已由本地 Atomsk 生成；超算上只运行 LAMMPS。

进入 `mixed_dis/hpc/`，先保证日志目录存在：

```bash
mkdir -p logs
```

H 阶段的 Slurm 任务不依赖 Python：它用 `bash`、`awk` 和 `sed` 读 tasklist、逐个设置临时目录并运行 LAMMPS。`run_site.py` 只用于本地小样本测试。

## 当前状态（2026-12-25，芯偏移符号修正后）

- 16 个角度的 reference 和 baseline 已完成，`reference/energies.json` 状态为 `cluster_recomputed`。
- 旧 H 结果只保存了弛豫后的总能量和插氢前坐标；已归档到 `withH/<id>/results_pre_relaxed/`，不要再使用。
- 当前 `withH/<id>/results/` 为空，等待本次 H 重算。
- 16 个角度已按 `-0.005` 偏移重建 baseline 输入和 model；旧 baseline 输出、旧 DXA/sites/chunks/results 已清除。需先在超算重跑 baseline，再重新生成 DXA、`xc/yc`、sites 和 `hpc/tasklist.csv`。

## 1. 体相参考能量（已完成）

如果以后需要重算，执行：

```bash
sbatch reference.slurm
```

完成后检查：

```text
../reference/Fe_base/Ebulk.txt
../reference/Fe_base_H/Ebulk_H.txt
```

下载回本地后更新 `reference/energies.json`：

```powershell
python common/tools/build_reference_energies.py
```

## 2. 无氢基线（已完成）

全部 16 个角度已完成。每个角度应包含：

```text
Edis.txt
relaxed0_ref.data
relaxed0_ref.dump
log.lammps
```

`baseline.slurm` 的数组下标对应 `angles.csv` 的行顺序。若以后新增角度，只提交新增的数组下标即可。H 阶段使用超算生成的同一份 `relaxed0_ref.data`，不要用本地 smoke 数据。

## 3. 找 H 位点（本地，已完成）

```bash
python common/tools/find_sites.py --angle <angle_id>
```

16 个角度的 `withH/<id>/sites.csv` 已生成。

## 4. 本次 H 重算（16 角度）

### 4.1 本地生成全量 chunks 和 tasklist

在本地项目根目录执行：

```bash
python common/tools/split_sites.py --chunk-size 20
```

当前结果应为：

```text
hpc/tasklist.csv: 待 baseline 重跑后重新生成
16 angles
```

### 4.2 上传并提交

上传整个 `mixed_dis/` 后，在超算 `hpc/` 目录执行：

```bash
mkdir -p logs
bash submit_h.sh
```

如果集群限制并发任务数，可以手动限流，例如：

```bash
sbatch --array=0-599%100 h_sites.slurm
```

首次提交建议先跑一个块确认新结果格式：

```bash
sbatch --array=0-0 h_sites.slurm
```

完成后检查 `withH/u0_v-1/results/chunk_000.csv`：表头应包含 `x_H,y_H,z_H`，成功行应有 11 列；确认后再提交全量。已有成功行的块在重提时会自动跳过，不会重复计算。

### 4.3 本次结果格式

`withH/<id>/results/chunk_*.csv` 的表头固定为：

```text
angle,kind,idx,x,y,z,E_dis_H,status,x_H,y_H,z_H
```

- `x,y,z`：插氢前的候选位点，仅作溯源；
- `E_dis_H`：弛豫后的总势能；
- `x_H,y_H,z_H`：弛豫后的 H 最终坐标；
- `r_final`、`Eb`：由本地 `collect_max.py` 根据最终坐标计算，不写入 HPC 原始结果。

**画图、summary_max 和一切空间分布只能用 `x_H,y_H,z_H`。** 如果现有结果文件还是旧表头，`run_chunk.sh` 会报错退出，必须先归档旧结果再重跑。

### 4.4 run_chunk.sh 对每个位点做什么

- 创建临时目录；
- 复制 H 输入模板并 links 势函数/无氢弛豫结构；
- 用 sed 填入 H 坐标；
- 执行单核 LAMMPS；
- 用 awk 读取 `E_DIS_H` 和弛豫后的 H 坐标并写入 chunk 结果；
- 成功后删除临时目录。

每个数组任务只申请一个核，内部按顺序处理一个 chunk 中的最多 20 个位点。整个 H 阶段不需要超算 Python，不要用跨节点 MPI。

## 5. 计算完成后的本地汇总

下载 `withH/*/results/chunk_*.csv` 和 `hpc/logs/` 到本地，在项目根目录执行：

```powershell
python common/tools/collect_max.py
python analysis/plot_eb_landscape_mixed.py
python analysis/make_landscape_contact.py
python analysis/plot_max_vs_theta.py
python analysis/plot_all_sites_eb.py
```

## 注意

- 不要在生产环境使用 `node00`。
- 超算上没有 Atomsk 和 numpy/scipy；模型生成、找位点、汇总和出图都在本地完成。H 阶段只用 bash/awk/sed 和 LAMMPS，不依赖 Python。
- `run_site.py` 只用于本地 smoke，不在超算上调用。
- 如果作业日志出现 `C_INCLUDE_PATH: unbound variable`，原因是旧的 `env.sh` 在 `set -u` 下加载了 `/public/software/gcc-12.2.0/env.sh`。当前 `hpc/env.sh` 已处理该问题；上传新的 `env.sh` 后重新提交或等待作业启动即可。
- 旧坐标结果在 `withH/<id>/results_pre_relaxed/`，不要在 `results/` 里混入旧表头文件。
- `hpc/tasklist_3angles_full.csv` 是旧流程留档，不参与本次提交；本次只使用 `hpc/tasklist.csv` 和 `hpc/submit_h.sh`。
