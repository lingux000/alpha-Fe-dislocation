# 变更记录

本文件按提交记录说明每次代码修改的**问题、改动和验证**。Git 的 `diff` 能看到“改了什么”，这里补充“为什么改”。

## 2026-12-25

### `4414ccd` 清理 H chunk 的 scratch 目录

- **发现的问题**：每个 chunk 成功后只删除位点级 scratch 子目录，`withH/<id>/scratch/` 父目录仍残留为空目录。
- **改动**：`hpc/run_chunk.sh` 改为每个数组任务使用独立的 `scratch/task_<array>_<pid>/`；成功位点删除子目录，任务结束后用 `rmdir` 尝试删除 task 目录和父 scratch 目录；并行任务存在时 `rmdir` 失败但不影响其他任务。
- **验证**：脚本清理逻辑按目录空/非空处理；失败位点的 scratch 仍保留用于排查。

### `64df6bf` 修正 16 角度芯偏移符号并重建 baseline

- **发现的问题**：`test_screw_center` 用 `-0.005` 偏移，生产 16 角度的 `geometry.py`/`geometry.in.tpl` 仍为 `+0.005`，导致生产螺位错芯没有测试中的三重螺旋对称性。
- **改动**：生产 `common/tools/geometry.py`、`common/templates/geometry.in.tpl` 统一改为 `xdis=xbox/2-px*0.005`、`ydis=ybox/2-py*0.005`；用 `make_cases.py`、`make_models.py` 重建 16 个角度的输入和 `model.lmp`；删除旧 `+0.005` 的 baseline/H 派生输出。
- **验证**：新 `baseline/u1_v0/model.lmp` 与测试模型逐字节一致；`check_cases.py --stage geometry` 通过。

### `45f130d` 取消 u1_v0 复用特例

- **发现的问题**：`u1_v0` 曾直接复用测试目录的 baseline 输出，破坏了 16 角度批量流程的一致性。
- **改动**：删除 `u1_v0` 复用的 `relaxed0_ref.*`、`Edis.txt`、`log.lammps`、`sites.csv`，将 `xc/yc` 重置为 `null`，更新 README。
- **验证**：16 个角度的 baseline 输出和 sites 均为空，全部等待统一重跑。

### `9519f0c` 关闭 OVITO 的 Anaconda 警告

- **发现的问题**：OVITO 3.17.2 在 Anaconda 中以 PyPI 包运行时，每次导入都会打印 `UserWarning: ...OVITO...PyPI`。
- **改动**：在生产/测试 `run_dxa_export.py` 中、`import ovito` 之前加入 `warnings.filterwarnings("ignore", message=".*OVITO.*PyPI")`。
- **验证**：用 Anaconda Python 做 import 检查，无该警告；未改变 DXA 计算逻辑。

### `76a2722` 调整 landscape 中 Fe 的透明度

- **发现的问题**：landscape 图中 Fe 原子挡住了下方 H 点，不利于观察 H 分布。
- **改动**：Fe 主层 alpha `0.50→0.25`，内部两层 `0.20→0.08`、`0.08→0.03`，halo `0.045→0.025`；同时更新测试目录副本。
- **验证**：重新生成 16 张 landscape 和总览图，H 点可透过 Fe 层观察。

### `94c1aee` 仓库结构和文档整理

- **发现的问题**：README 与旧流程混杂；测试/文档/一次性生成脚本混在 Git 跟踪中；analysis 代码与输出混放；势函数被 `.gitignore` 排除；参考能量脚本命名不清。
- **改动**：
  - 重写根 `README.md`，补全混合位错流程和脚本参数；原 `mixed_dis/README.md` 移到本地 docs。
  - `analysis/` 分为 `scripts/`、`reference/`、`results/`、`figures/`，脚本路径同步更新。
  - `withH/`、`docs/`、`test_screw_center/`、`analysis/results/`、`analysis/figures/` 忽略；测试目录移到仓库外。
  - `common/potential/PotentialB_Mod3_H3.fs` 纳入 Git。
  - `update_references.py` 重命名为 `build_reference_energies.py`，保留参考能量计算。
  - `make_cases.py`、`rotate_cij.py` 等维护脚本本地保留但不再入库。
  - 删除 `plot_slip_plane_16_directions.py`、`export_geometry.py`、`run_site.py` 的跟踪。
- **验证**：运行 `collect_max.py` 和 4 个绘图脚本，确认新目录下结果和图片正常生成。

## 说明

`64df6bf` 和 `94c1aee` 是较大的提交：前者包含生成后的 16 角度 baseline 输入，后者包含目录迁移和文件删除。后续应把“代码逻辑修改”和“生成数据/结构迁移”分开提交，并在提交信息中写清问题和验证。

查看每次修改：

```powershell
git log --oneline --decorate
git show <commit> --stat
git show <commit>
git show <commit> -- path/to/file
git log -p -- path/to/file
git blame path/to/file
```
