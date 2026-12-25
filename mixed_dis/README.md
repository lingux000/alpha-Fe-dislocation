# 混合位错氢俘获：角度扫描流程

> 文件夹和 case id 已从旧的 `00–09` 改为稳定的 `u<u>_v<v>` 形式，例如 `u0_v-1`、`u1_v0`。旧编号对照见 `analysis/id_mapping_old_to_new.csv`。

## 当前状态（2026-12-25，芯偏移符号修正后）

- 16 个角度的 `geometry.py`、`geometry.in.tpl` 已统一改为 **`xdis = xbox/2 - px*0.005`、
  `ydis = ybox/2 - py*0.005`**；新 `model.lmp` 已本地重建。
  `baseline/u1_v0/model.lmp` 与 `test_screw_center/baseline/screw_center_neg/model.lmp`
  逐字节一致。
- `u1_v0` 直接复用同模型测试的 baseline 输出，DXA 得到
  `xc=72.3094, yc=69.9909`，重新取点 219 个。
- 其余 15 个角度的旧 `relaxed0_ref.data/.dump`、`Edis.txt`、旧 DXA 表、旧 sites/chunks/results
  已清除；需要把新 `model.lmp` 上传超算重跑 baseline。baseline 回来后再执行
  DXA → `xc/yc` → `find_sites` → `split_sites`。
- `analysis/dxa/`、`hpc/tasklist.csv` 目前不完整，等待新的 baseline 后统一重建。
- 旧 H 结果已清除，`withH/*/results/` 当前为空；`withH/u1_v0/sites.csv` 已生成。

### 超算 baseline 重跑后

```powershell
# 对每个角度（示例 u0_v-1）
& "D:\anaconda\python.exe" common\tools\run_dxa_export.py --root . --angle u0_v-1
python common\tools\update_core_from_dxa.py --root . --angle u0_v-1 --table analysis\dxa\u0_v-1_dxa.csv
python common\tools\find_sites.py --angle u0_v-1
# 全部角度完成后
python common\tools\split_sites.py --chunk-size 20
```

HPC 结果表头仍为：

```text
angle,kind,idx,x,y,z,E_dis_H,status,x_H,y_H,z_H
```

`x,y,z` 仅作插氢前溯源，画图/汇总只能用 `x_H,y_H,z_H`。

### 补充图表

- `analysis/fig_all_sites_vs_theta.png`：H 位点的 Eb 分布（只依赖能量、不涉及坐标；本次 H 重算后由 `plot_all_sites_eb.py` 重新生成 16 角度版本）。
- `analysis/slip_plane_16_directions.png`：`{1-10}` 滑移面内的 Fe 原子、`b ∥ [111]`、参考 `[11-2]` 和 16 条约化位错线方向，标注每条线的角度，无坐标轴。
- `analysis/slip_plane_16_reduced_vectors.csv`：16 个 `ξ` 的原始/约化整数矢量及约化模长。

### 交互演示

- `analysis/bcc_mixed_dislocation_demo.html`：单文件 HTML，展示 BCC Fe 单位长度点阵、`{1-10}` 面原子筛选、`[111]` / `[11-2]` / `ξ = u[111] + v[11-2]` 矢量、16 个角度预设和 `u/v` 滑块，自动计算与 `[111]` 的夹角。

### 芯区 H 结合能地图

按旧 111-110 风格为每个角度生成，见 `analysis/landscapes/`：

- `eb_landscape_<id>_allz.png`：所有 z 层投影（只保留 all-z 版本）；
- `analysis/landscape_16angles_ppt.png`：16 个角度按 θ 从小到大拼成的 16:9 PPT 画幅总览（6×3 版面，右下仅保留收窄的共享 colorbar，无标题和文字图例）。

脚本和说明见 `analysis/plot_eb_landscape_mixed.py`、`analysis/make_landscape_contact.py`、`analysis/landscapes/README.md`。地图上的彩色点只能使用 `all_results.csv` 中的 `x_H,y_H,z_H` 以及由它们算出的 `r_final`；旧插氢前地图已归档到 `analysis/_pre_relaxed_20261223/landscapes/`。

### 补角度候选

`analysis/extra_angle_candidates.csv` 列出了若干可选角度的 `(u,v)`、`θ`、`pz` 和预计位点数。候选表前六个角度已经加入 `angles.csv`，并在本地生成模型/输入；剩余候选尚未加入。预计位点数是按当前“每 Å pz 约 85 个位点”的经验估算，不是实际已算结果。

新增角度的流程是：

1. 在 `angles.csv` 末尾追加一行，例如 `u8_v1,8,1,10.02`；
2. 本地执行 `make_cases.py` 和 `make_models.py`；
3. 上传 `angles.csv`、新的 `baseline/<id>/` 目录和 `hpc/baseline.slurm`；
4. 只对新增行提交 baseline（当前新增行对应数组下标 10–15）：

   ```bash
   sbatch --array=10-15 baseline.slurm
   ```
5. 下载新角度的 `relaxed0_ref.data`、`Edis.txt`；
6. 本地运行 `find_sites.py --angle <new_id>`；
7. 用 `split_sites.py --angles "<new_ids>"` 生成新的 chunks/tasklist，上传并提交 H。

文件夹 ID 使用 `u<u>_v<v>`，追加新角度不需要重排旧编号。

> 超算默认环境没有 Atomsk，Python 也没有 numpy/scipy。因此：**Atomsk 建模、`find_sites`、汇总出图在本地；LAMMPS 计算在超算。** H 阶段在超算上也不使用 Python，由 `hpc/run_chunk.sh`（bash/awk/sed）驱动。

## 目录

```text
angles.csv                 16 个角度 (id,u,v,theta)
common/
  elastic/                 基础 Cij 和旋转校验
  potential/               Fe-H 势
  templates/               输入模板
  tools/                   geometry/rotate_cij/make_cases/make_models/find_sites/run_site/split_sites/collect_max/check_cases/update_references
baseline/<id>/             每个角度的模型和输入；超算上跑无氢基线
withH/<id>/                每个角度的 sites/chunks/results；results_pre_relaxed 是旧坐标存档
reference/                 2000 原子 Fe_base / Fe_base_H 参考
hpc/                       Slurm 脚本和日志目录
analysis/                  汇总和出图；_pre_relaxed_20261223 是旧坐标结果存档
```

## 本次 16 角度 H 重算流程（2026-12-23）

旧的 H 结果已归档，当前 `withH/<id>/results/` 为空，等待重新计算。

1. 本地已生成全量 chunks/tasklist：

   ```powershell
   python common/tools/split_sites.py --chunk-size 20
   ```

   结果为 `hpc/tasklist.csv`：16 个角度、600 块、11,820 个位点。
2. 把整个 `mixed_dis/` 上传到超算（保持目录结构），进入 `hpc/`：

   ```bash
   mkdir -p logs
   bash submit_h.sh
   ```

   如果集群限制单个数组的并发任务数，可以手动限制，例如：

   ```bash
   sbatch --array=0-599%100 h_sites.slurm
   ```
3. 每个数组任务顺序处理一个 chunk（最多 20 个位点），成功结果写入
   `withH/<id>/results/chunk_*.csv`，表头为：

   ```text
   angle,kind,idx,x,y,z,E_dis_H,status,x_H,y_H,z_H
   ```
4. 计算完成后，下载 `withH/*/results/chunk_*.csv` 和 `hpc/logs/` 到本地，然后在项目根目录执行：

   ```powershell
   python common/tools/collect_max.py
   python analysis/plot_eb_landscape_mixed.py
   python analysis/make_landscape_contact.py
   python analysis/plot_max_vs_theta.py
   python analysis/plot_all_sites_eb.py
   ```

`collect_max.py` 会读取 `x_H,y_H,z_H` 并计算 `r_final` 和 `Eb`；如果结果缺少最终 H 坐标，会直接报错，不会退回插氢前坐标。

## 本地已完成的操作

```powershell
python common/tools/geometry.py
python common/tools/rotate_cij.py --validate
python common/tools/make_cases.py
python common/tools/make_models.py
python common/tools/check_cases.py --stage geometry
```

`make_models.py` 只生成 `model.lmp`。本地试跑无氢基线用了本地 LAMMPS，结果已经清理，不能当作超算结果使用。

## 历史运行记录（修正前，保留作复现参考）

以下记录是 2026-12-23 修正前的建模、reference、baseline 和旧 H 能量阶段，仅保留作复现参考；H 结果必须按上一节重算。

1. 进入 `hpc/`，创建 `logs/`；
2. `sbatch reference.slurm`；
3. 下载 `Ebulk.txt`、`Ebulk_H.txt`，本地执行：

   ```powershell
   python common/tools/update_references.py
   ```
4. 先跑三个角度的 baseline（数组下标对应 `angles.csv` 的行顺序；5=`u1_v0`、0=`u0_v-1`、7=`u2_v1`）：

   ```bash
   sbatch --array=5,0,7 baseline.slurm
   ```
5. 下载这三个角度的 `relaxed0_ref.data` / `relaxed0_ref.dump` / `Edis.txt`；
6. 本地找位点：

   ```powershell
   python common/tools/find_sites.py --angle u1_v0
   python common/tools/find_sites.py --angle u0_v-1
   python common/tools/find_sites.py --angle u2_v1
   ```
7. 本地先生成 **H 小样本** chunks（每个角度 5 个位点）：

   ```powershell
   python common/tools/split_sites.py --angles "u0_v-1,u1_v0,u2_v1" --chunk-size 5 --limit-per-angle 5
   ```
8. 上传 sites/chunks/tasklist，再在超算上：

   ```bash
   bash submit_h.sh
   ```

   小样本通过后，可重新生成全量 chunks：

   ```powershell
   python common/tools/split_sites.py --angles "u0_v-1,u1_v0,u2_v1" --chunk-size 20
   ```
9. 下载 `withH/*/results/chunk_*.csv`，本地：

   ```powershell
   python common/tools/collect_max.py
   python analysis/plot_max_vs_theta.py
   ```

前三个角度全部检查通过后，再跑其余 7 个。

## 重要约定

- H 结果中的 `x,y,z` 只作插氢前溯源；**所有出图、汇总和 `summary_max` 的最大位点坐标只能用 `x_H,y_H,z_H`**，`r_final` 由最终坐标计算；
- 旧插氢前结果在 `withH/<id>/results_pre_relaxed/` 和 `analysis/_pre_relaxed_20261223/`，禁止用于最终图或表；
- 无氢基线和 H 阶段的 **无氢起点都必须是超算上生成的同一份 `relaxed0_ref.data`**；
- `find_sites` 和 H 阶段读的是同一个文件；
- H 阶段不执行 `build.in`、Atomsk 或 Cij；
- 每个 H 任务单核，用 Slurm 作业数组，不做跨节点 MPI；
- `reference/energies.json` 当前状态为 `cluster_recomputed`。
