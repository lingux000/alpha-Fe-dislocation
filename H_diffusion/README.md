# α-Fe 位错芯单氢 NVT-MSD 扩散工程

本目录在本周 `mixed_dis/` 静力学氢俘获结果的基础上，对每个角度选取 `summary_max.csv`
中结合能最高的 H 位点，在有限温度下插入 1 个 H，做 NVT 平衡、NVT 生产采样并分析
H 的脱钉与扩散。工程通过 `-var` 参数化，可扩展到全部 16 个角度 × 温度。

本工程按用户指定放在仓库根目录 `H_diffusion/`，只读取相邻的 `mixed_dis/`，不修改
`mixed_dis/` 下任何已有文件。

## 1. 目录

```text
H_diffusion/
├─ README.md
├─ .gitignore
├─ lattice/
│  ├─ in.lattice                 # 10×10×10 BCC Fe, NPT iso P=0, 400/500/600 K
│  ├─ summarize_lattice.py       # 读 lattice_T*.dat -> a_T.csv（默认丢弃前一半样本）
│  ├─ a_T.csv                    # 本地已生成的标定结果
│  └─ runs/T{400,500,600}/       # 本地标定的 LAMMPS 输出（不入库）
├─ common/
│  ├─ run_H_md.in                # 单氢 NVT-MSD 模板（-var 驱动）
│  ├─ prepare_case.py            # summary_max + case.json + a_T -> cases/runs/tasklist
│  └─ scale_from_aT.py           # 按温度读取 a_T.csv 的 scale_s
├─ cases/<angle>/case.json       # 角度级配置（基线、位点、各温度记录）
├─ runs/<angle>/                 # 运行时产出；每温度一个 T<T>/ 子目录
│  ├─ case.json                  # 该角度配置副本
│  └─ T<T>/
│     ├─ case.json               # 该次运行的自描述配置（由 prepare_case 写入）
│     ├─ log.lammps, msd_H.dat, H_traj.dump, all_check.dump, final.restart
│     └─ analysis/               # analyze_h_msd.py 输出
├─ hpc/
│  ├─ env.sh                     # 与 mixed_dis 相同的 LAMMPS/OpenMPI 环境
│  ├─ run_lattice.slurm          # 3 个温度串行标定 + 汇总 a_T.csv
│  ├─ submit_lattice.sh
│  ├─ run_h_md.slurm             # 数组作业：tasklist.csv 一行 = 一个 angle×温度
│  ├─ submit_h_md.sh
│  └─ tasklist.csv               # prepare_case.py 生成
├─ analysis/
│  └─ analyze_h_msd.py           # 日志 QC、脱钉诊断、MSD 拟合与出图
└─ local_tests/                  # 本地冒烟测试现场（不入库）
```

## 2. 最短操作顺序（HPC ↔ 本地）

1. **上传**：整个 `H_diffusion/`，以及同级 `mixed_dis/` 中的
   `common/potential/PotentialB_Mod3_H3.fs` 和 `baseline/<angle>/relaxed0_ref.data`。
2. **超算标定**：`cd H_diffusion/hpc && bash submit_lattice.sh`。
   完成后 `lattice/a_T.csv` 由 `run_lattice.slurm` 自动汇总；
   若超算没有 Python，则把 `lattice/runs/T*/lattice_T*.dat` 下载回本地，
   再执行 `python lattice/summarize_lattice.py --runs-dir lattice/runs --out lattice/a_T.csv`。
3. **下载缩放因子**：把 `lattice/a_T.csv` 下载回本地 `H_diffusion/lattice/a_T.csv`。
4. **本地建立新 case**：`python common/prepare_case.py --angle u1_v0`。
   这一步读取 `a_T.csv`、`summary_max.csv` 和 `case.json`，生成
   `cases/u1_v0/case.json`、`runs/u1_v0/T*/case.json` 和 `hpc/tasklist.csv`。
   注意：这里只生成“模型参数/case”，不单独写新的 `.data` 文件；真正的缩放、
   插 H、静态最小化和 NVT 都在 `common/run_H_md.in` 作业启动时完成。
5. **回传并跑 NVT**：把更新后的 `H_diffusion/`（至少包含 `cases/`、
   `runs/<angle>/T*/case.json`、`hpc/tasklist.csv`）传回超算，执行
   `cd H_diffusion/hpc && bash submit_h_md.sh`。
6. **下载并后处理**：把 `runs/<angle>/T*/` 下的 `H_traj.dump`、`msd_H.dat`、
   `log.lammps` 下载回本地，执行
   `python analysis/analyze_h_msd.py --angle u1_v0`。

## 3. 流程

### 3.1 体相晶格常数标定（模块 A）

```bash
cd H_diffusion/hpc
bash submit_lattice.sh
# 或本地（在空目录里）：
# lmp -in ../lattice/in.lattice -var TEMP 500 -var POT_FILE <path>/PotentialB_Mod3_H3.fs
```

`in.lattice` 建立 10×10×10 常规 BCC 胞（2000 原子），在 400/500/600 K、P = 0 bar
下做 NPT `iso`，`timestep = 0.001 ps`、`Tdamp = 0.1 ps`、`Pdamp = 1.0 ps`；
平衡 50000 步后采样 100000 步（每 100 步一个点）。`run_lattice.slurm` 最后调用
`summarize_lattice.py` 写 `lattice/a_T.csv`，默认丢弃采样段前一半（按任务书“后半段”），
对剩余 `lx/10, ly/10, lz/10` 求平均：

```text
T_K, a_T_A, scale_s, a_std_A, n_samples, temp_avg_K, press_avg_bar
```

当前 [a_T.csv](lattice/a_T.csv) 结果：

| T_K |    a_T_A |  scale_s |  a_std_A | n_samples | temp_avg_K | press_avg_bar |
| --: | -------: | -------: | -------: | --------: | ---------: | ------------: |
| 400 | 2.862499 | 1.002521 | 0.001411 |       501 |     399.74 |          9.71 |
| 500 | 2.865061 | 1.003419 | 0.001404 |       501 |     500.17 |          5.20 |
| 600 | 2.867927 | 1.004422 | 0.001440 |       501 |     600.54 |         -7.08 |

`common/scale_from_aT.py` 提供 `get_scale(temp, csv_path)` 和命令行：

```bash
python common/scale_from_aT.py --temp 500
```

### 3.2 生成 case 与 tasklist（模块 B）

```bash
cd H_diffusion
python common/prepare_case.py --angle u1_v0
# 以后全部角度：
# python common/prepare_case.py --all
# 任意角度/温度子集：
# python common/prepare_case.py --angles u1_v0,u2_v1 --temperatures 400,600
```

脚本从以下位置取数：

- `mixed_dis/analysis/results/summary_max.csv`：该角度 `max_Eb_eV` 最大的位点
  （`max_kind/max_idx/max_x_H/max_y_H/max_z_H`）；
- `mixed_dis/baseline/<angle>/case.json`：`xc/yc/pz/xbox/ybox/zbox/theta_deg`；
- `H_diffusion/lattice/a_T.csv`：该温度的 `scale_s`。

盒子按 `change_box ... scale ... remap` 绕盒子中心缩放，因此 H 插入坐标和位错芯参考坐标
都按同一中心缩放公式 `center + SCALE*(value-center)` 计算；`prepare_case.py` 从
`relaxed0_ref.data` 读取缩放前的盒子边界并写入 `baseline.box_bounds_before_A`，同时把
缩放后的插入坐标和缩放后的位错芯坐标写入 `case.json`，分析脚本使用同一规则。

默认参数（可在 LAMMPS/`slurm` 提交时用环境变量覆盖）：

| 参数               |                      默认 | 说明                                                        |
| ------------------ | ------------------------: | ----------------------------------------------------------- |
| `TEMP`           |                       400 | 目标温度 K                                                  |
| `SCALE`          |                       1.0 | `a(T)/a0`，由 `a_T.csv` 给出                            |
| `SEED`           |                     12345 | 速度初始化种子，`prepare_case` 为每个 angle×T 生成唯一值 |
| `X_H,Y_H,Z_H`    | 73.9193, 69.6112, 1.65744 | 0 K 最强位点（未缩放）                                      |
| `EQUIL_STEPS`    |                     40000 | 20 ps NVT 预平衡                                            |
| `PROD_STEPS`     |                    800000 | 400 ps NVT 采样（dt = 0.0005 ps）                           |
| `H_DUMP_EVERY`   |                       200 | 0.1 ps，单氢解包轨迹                                        |
| `ALL_DUMP_EVERY` |                     40000 | 20 ps，全原子快照（DXA 检查）                               |

### 3.3 超算运行（模块 C）

上传 `H_diffusion/`，并保证同级目录可访问
`mixed_dis/common/potential/PotentialB_Mod3_H3.fs`、
`mixed_dis/baseline/<angle>/relaxed0_ref.data`。若路径不同，提交前导出：

```bash
export MIXED_DIS_ROOT=/path/to/mixed_dis
```

```bash
cd H_diffusion/hpc
mkdir -p logs
bash submit_h_md.sh        # 按 tasklist.csv 行数自动提交 --array=0-(N-1)
```

每个数组任务只跑一个角度×温度，单核、单 MPI 进程。`run_h_md.slurm` 可用环境变量覆盖
`EQUIL_STEPS`、`PROD_STEPS`、`H_DUMP_EVERY`、`ALL_DUMP_EVERY`。当前 `u1_v0` 的
`tasklist.csv` 有 3 行（400/500/600 K）。

### 3.4 本地后处理（模块 D）

下载 `runs/<angle>/T<T>/` 的 `H_traj.dump`、`msd_H.dat`、`log.lammps`（以及 `case.json`）
后：

```bash
cd H_diffusion
python analysis/analyze_h_msd.py --angle u1_v0
# 或单个温度：
python analysis/analyze_h_msd.py --run-dir runs/u1_v0/T400
# 指定拟合区间（ps）：
python analysis/analyze_h_msd.py --angle u1_v0 --fit-start-ps 40 --fit-end-ps 160
# 只在 MSD 图中隐藏拟合线；D/R² 仍照常计算并写入 summary.csv：
python analysis/analyze_h_msd.py --angle u1_v0 --no-fit-line
```

每个温度目录下生成 `analysis/`：

- `analysis_summary.json`：全部原始指标；
- `msd_fit.png`：总 MSD、x/y/z 分量、拟合区间底色与 D、R²；使用 `--no-fit-line` 时
  仅隐藏图中的拟合线（拟合区间底色保留），`summary.csv` 中的 D/R² 等数值不受影响；
- `r_core_vs_time.png`：H 到按盒子中心缩放后的位错芯坐标的径向距离及 10/30/45 Å 阈值；
- `h_trajectory_xy.png`：相对位错芯的 H 平面轨迹；
- `summary.csv`（单次运行在运行目录，角度模式在 `runs/<angle>/`）：跨温度汇总表。

`analyze_h_msd.py` 做以下检查：

1. **日志 QC**：汇总所有 `Dangerous builds`、`Neighbor list builds`，识别运行时
   `ERROR`/`WARNING`/`Lost atoms`；解析最后一个生产阶段 thermo 块，给出
   `c_Tfree`（gpfree 组温度）均值/标准差、势能均值/标准差、线性漂移（eV/ps 和总 eV）。
2. **脱钉与边界**：输出 `r` 的初值/均值/标准差/最大值/终值，以及是否超过 10/30/45 Å；
   `r_max > 45 Å` 时 `warn_near_shell = true`。
3. **扩散拟合**：使用 `msd_H.dat`（若缺失则由 `H_traj.dump` 重建），默认取生产时间
   `[0.2T, 0.8T]` 做线性拟合，D_3D = slope/6，输出 Å²/ps、m²/s、cm²/s 以及 R²；
   `compute msdH gpH msd` 未使用 `com yes`。`msd_H.dat` 的 4 列顺序为
   `[x, y, z, total]`（已用 `H_traj.dump` 核对）。

## 4. 各模块输入与输出文件

### 4.1 模块 A：体相晶格常数标定

| 输入文件                                                             | 用途                                                                       |
| -------------------------------------------------------------------- | -------------------------------------------------------------------------- |
| `lattice/in.lattice`                                               | 10×10×10 BCC Fe 超胞，最小化后做 400/500/600 K、P=0 bar NPT `iso` 标定 |
| `mixed_dis/common/potential/PotentialB_Mod3_H3.fs`                 | 势函数，经 `-var POT_FILE` 传入                                          |
| `hpc/run_lattice.slurm`、`hpc/submit_lattice.sh`、`hpc/env.sh` | 超算提交、LAMMPS 环境和汇总流程                                            |

| 输出文件                                         | 说明                                                              |
| ------------------------------------------------ | ----------------------------------------------------------------- |
| `lattice/runs/T{400,500,600}/lattice_T<T>.dat` | 每温度 NPT 采样段时间序列：`TimeStep, Lx, Ly, Lz, Temp, Press`  |
| `lattice/runs/T{400,500,600}/log.lammps`       | 对应 LAMMPS 日志                                                  |
| `lattice/a_T.csv`                              | 由 `summarize_lattice.py` 汇总的 `a(T)`、`scale_s` 及统计量 |
| `hpc/logs/h_lattice_<jobid>.{out,err}`         | 超算作业 stdout/stderr                                            |

`lattice/summarize_lattice.py` 的输入是 `lattice/runs/T*/lattice_T*.dat`，输出是
`lattice/a_T.csv`；`common/scale_from_aT.py` 只读取 `lattice/a_T.csv`。

### 4.2 模块 B：case 生成与单氢 NVT-MSD 模拟

**Python 配置阶段（`common/prepare_case.py`）**

| 输入文件                                         | 用途                                                |
| ------------------------------------------------ | --------------------------------------------------- |
| `mixed_dis/analysis/results/summary_max.csv`   | 取该角度结合能最高的 H 位点 `max_*` 字段          |
| `mixed_dis/baseline/<angle>/case.json`         | 取位错芯 `xc/yc`、`pz`、盒子长度、`theta_deg` |
| `mixed_dis/baseline/<angle>/relaxed0_ref.data` | 读取缩放前盒子边界 `xlo/xhi/ylo/yhi/zlo/zhi`      |
| `lattice/a_T.csv`                              | 按温度读取 `scale_s`                              |

| 输出文件                        | 说明                                                                             |
| ------------------------------- | -------------------------------------------------------------------------------- |
| `cases/<angle>/case.json`     | 角度级配置：基线、最强位点、各温度缩放后的插入坐标和位错芯坐标                   |
| `runs/<angle>/case.json`      | `cases/<angle>/case.json` 的副本，便于随运行结果一起下载                       |
| `runs/<angle>/T<T>/case.json` | 单次运行自描述配置：温度、seed、`scale_s`、缩放坐标、模拟步数                  |
| `hpc/tasklist.csv`            | Slurm 数组任务表：`task_id,angle,temperature_K,seed,scale,x_H,y_H,z_H,run_dir` |

**LAMMPS 模拟阶段（`common/run_H_md.in`）**

| 输入                                                                  | 用途                                                               |
| --------------------------------------------------------------------- | ------------------------------------------------------------------ |
| `mixed_dis/baseline/<angle>/relaxed0_ref.data`                      | 基线位错构型，经 `-var DATA_FILE` 传入，作为 `read_data` 输入  |
| `mixed_dis/common/potential/PotentialB_Mod3_H3.fs`                  | 势函数，经 `-var POT_FILE` 传入                                  |
| `-var` 参数：`TEMP SCALE SEED X_H Y_H Z_H`                        | 温度、缩放因子、随机种子、0 K 最强 H 位点坐标                      |
| `-var` 参数：`EQUIL_STEPS PROD_STEPS H_DUMP_EVERY ALL_DUMP_EVERY` | 预平衡/生产步数与轨迹输出间隔                                      |
| `runs/<angle>/T<T>/case.json`                                       | 不被 LAMMPS 直接读取；供后处理和结果溯源使用，参数与 tasklist 一致 |

| 输出文件（位于 `runs/<angle>/T<T>/`） | 说明                                                                        |
| --------------------------------------- | --------------------------------------------------------------------------- |
| `log.lammps`                          | LAMMPS 日志，包含 thermo、`Dangerous builds`、`Neighbor list builds` 等 |
| `msd_H.dat`                           | `fix ave/time` 输出的 H MSD 时间序列，列顺序 `TimeStep, x, y, z, total` |
| `H_traj.dump`                         | 单氢高频解包轨迹：`id type xu yu zu vx vy vz`                             |
| `all_check.dump`                      | 全原子低频快照：`id type xu yu zu`，用于 OVITO/DXA 检查位错芯             |
| `final.restart`                       | 生产结束时的 restart 文件，用于续算                                         |

### 4.3 模块 C：超算 Slurm 脚本

| 输入文件                                                             | 用途                                                                           |
| -------------------------------------------------------------------- | ------------------------------------------------------------------------------ |
| `hpc/env.sh`                                                       | 加载 `lammps-2Aug2023-openmpi` 环境，设置 `OMP_NUM_THREADS=1`、`LMP_CMD` |
| `hpc/run_lattice.slurm`、`hpc/submit_lattice.sh`                 | 运行模块 A 标定并汇总 `a_T.csv`                                              |
| `hpc/run_h_md.slurm`、`hpc/submit_h_md.sh`、`hpc/tasklist.csv` | 按 tasklist 提交 angle×温度数组任务                                           |
| `common/run_H_md.in` 及其 `-var` 参数                            | 每个数组任务调用的 LAMMPS 模板                                                 |
| `mixed_dis` 中的势函数和 `relaxed0_ref.data`                     | 每个 MD 任务的物理输入                                                         |

| 输出文件                                    | 说明                                  |
| ------------------------------------------- | ------------------------------------- |
| `hpc/logs/h_lattice_<jobid>.{out,err}`    | 模块 A 作业日志                       |
| `hpc/logs/h_md_<jobid>_<array>.{out,err}` | 模块 C 数组任务作业日志               |
| `lattice/runs/T*/`、`lattice/a_T.csv`   | `run_lattice.slurm` 触发模块 A 产出 |
| `runs/<angle>/T<T>/` 下全部模拟产出       | `run_h_md.slurm` 触发模块 B 产出    |

### 4.4 模块 D：后处理与诊断

| 输入文件                                                       | 用途                                                   |
| -------------------------------------------------------------- | ------------------------------------------------------ |
| `runs/<angle>/T<T>/H_traj.dump`                              | 计算 H 脱钉距离 `r(t)`、轨迹图，并校验 `msd_H.dat` |
| `runs/<angle>/T<T>/msd_H.dat`                                | 读取总 MSD 与 x/y/z 分量，做线性拟合得到 D             |
| `runs/<angle>/T<T>/log.lammps`                               | 日志 QC 和生产阶段温度/势能统计                        |
| `runs/<angle>/T<T>/case.json` 或 `cases/<angle>/case.json` | 读取 `scale_s`、缩放后位错芯坐标、时间步长           |
| `lattice/a_T.csv`                                            | 当 `case.json` 缺少 `scale_s` 时的回退来源         |

| 输出文件                                             | 说明                                                                   |
| ---------------------------------------------------- | ---------------------------------------------------------------------- |
| `runs/<angle>/T<T>/analysis/analysis_summary.json` | 单次运行全部指标：QC、温度/势能统计、脱钉距离、MSD 拟合 D/R²          |
| `runs/<angle>/T<T>/analysis/msd_fit.png`           | 总 MSD、x/y/z 分量、拟合区间与拟合线（`--no-fit-line` 可隐藏拟合线） |
| `runs/<angle>/T<T>/analysis/r_core_vs_time.png`    | H 到缩放后位错芯的径向距离和 10/30/45 Å 阈值                          |
| `runs/<angle>/T<T>/analysis/h_trajectory_xy.png`   | 相对位错芯的 H 平面轨迹                                                |
| `runs/<angle>/summary.csv`                         | 角度模式下跨温度汇总表；单次运行模式写到运行目录或 `--out-dir`       |

## 5. LAMMPS 模板核对（模块 B 要点）

`common/run_H_md.in` 的执行顺序：

1. `units metal`、`dimension 3`、`boundary p p p`、`atom_style atomic`、
   `atom_modify map array`；直接 `read_data ${DATA_FILE}`（数据文件已含 3 个 atom type、
   质量和完整周期盒子）；随后 `pair_style eam/fs` + `pair_coeff * * ${POT_FILE} Fe H Fe`、
   `neigh_modify every 1 delay 0 check yes`。
2. 记录缩放前的 `xlo/xhi/ylo/yhi/zlo/zhi`；`change_box all x scale ${SCALE} y scale ${SCALE} z scale ${SCALE} remap`。
3. 按盒子中心缩放公式插入 H：
   `xins = xlo_after + SCALE*(X_H - xlo_before)`（y、z 同理），
   `create_atoms 2 single ... units box`；
   `gpshell type 3`、`gpH type 2`、`gpfree subtract all gpshell`，打印并断言 `count(gpH)==1`；
   `fix fixshell gpshell setforce 0 0 0`、`velocity gpshell set 0 0 0`；
   `minimize 0 1e-4 10000 10000`；打印缩放前后 Lx/Ly/Lz、插入目标、最小化前后 H 坐标与各类型计数。
4. `reset_timestep 0`、`timestep 0.0005`；仅 `gpfree` 用
   `velocity gpfree create ${TEMP} ${SEED} mom yes rot no dist gaussian`；
   `fix fixnvt gpfree nvt temp ${TEMP} ${TEMP} 0.05`；跑 `EQUIL_STEPS`。
5. `reset_timestep 0`；`compute msdH gpH msd`（**无 com yes**）；
   `fix savemsd gpH ave/time 200 1 200 c_msdH[1] c_msdH[2] c_msdH[3] c_msdH[4] file msd_H.dat mode scalar`；
   `dump dH gpH custom ${H_DUMP_EVERY} H_traj.dump id type xu yu zu vx vy vz`；
   `dump dAll all custom ${ALL_DUMP_EVERY} all_check.dump id type xu yu zu`；
   `run ${PROD_STEPS}`；`write_restart final.restart`；`print "All done!"`。

说明：

- 已去掉 `create_box` + `read_data ... add append` 的旧写法，直接 `read_data`，从而消除
  `Non-zero image flags with growing box` 警告。
- 温度缩放由 `change_box` 绕盒子中心完成，同时作用于盒子、Fe 原子；H 插入和位错芯参考
  坐标使用同一中心缩放公式，不再绕原点缩放。
- 温度缩放后固定壳层厚度随盒子一起缩放。
- 生产中 `fix fixnvt` 与 `fix fixshell` 保持有效；`fix fixshell` 只作用于 `gpshell`。
- 续算时可在 `runs/<angle>/T<T>/` 用 `final.restart` 接续；注意重新定义 `region`、
  势函数和组（`read_restart` 不会自动恢复所有输入脚本变量）。默认 400 ps 不够时
  把 `PROD_STEPS` 调大，或从 restart 另起目录继续采样。
