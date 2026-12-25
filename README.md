# alpha-Fe-dislocation

α-Fe 位错与氢俘获的 LAMMPS 模拟及 Python 后处理代码。

## 目录

| 目录 | 内容 |
| --- | --- |
| `Fe_base/` | 基体参考模型的建模与弛豫输入 |
| `Fe_base_H/` | 含氢基体参考模型 |
| `Fe_dis/` | 位错模型（无氢） |
| `Fe_dis_H/` | 含氢位错模型、氢位点搜索与批量后处理 |
| `mixed_dis/` | 混合位错角度扫描流程，说明见 [`mixed_dis/README.md`](mixed_dis/README.md) |

各子目录的 `README*.md` 记录了对应流程；LAMMPS 输入为 `*.in`，Python 脚本分布在子目录以及 `common/tools/`、`analysis/` 中。

## 版本管理范围

仓库跟踪源码、输入脚本（`*.in`、`*.py`、`*.sh`、`*.bat`、`*.slurm` 等）、文档和少量输入表。`.gitignore` 排除：

- 大型模拟数据：`*.zip`、`*.lmp`、`*.data`、`*.dump`、`*.fs`、`*.pkl`、`*.npy`、`*.npz`
- 运行日志与临时输出：`*.log`、`*.lammps`、`*.err`、`*.out`、`*.tmp`、`*.bak`
- 生成图：`*.png`、`*.jpg`、`*.jpeg`、`*.fig`
- 结果与临时目录：`results/`、`chunks/`、`scratch/`、`logs/`、`landscapes/`、`__pycache__/`
- 结果 CSV：默认排除 `*.csv`，只保留输入表 `angles.csv`、`sites.csv`、`tasklist.csv`、`id_mapping_old_to_new.csv`

如需把某些结果或数据纳入版本管理，在 `.gitignore` 里增加 `!` 例外（并确保所在目录未被整体忽略）。
