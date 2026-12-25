# 这套代码怎么读

这份指南按“从物理问题到脚本实现”的顺序讲。先看整体，再看单个文件，不要一上来逐行读所有 Python。

## 1. 先记住四件事

### 物理量

最终要算的是每个角度下的最大氢俘获能：

```text
Eb = (E_bulk+H - E_bulk) - (E_dis+H - E_dis)
```

其中：

- `E_bulk`：无位错、无 H 的体相能量；
- `E_bulk+H`：无位错、含一个 H 的体相能量；
- `E_dis`：无氢弛豫后的位错能量；
- `E_dis+H`：在同一个位错结构里插入一个 H 并弛豫后的能量。

`Eb > 0` 表示 H 更偏向位错芯，是俘获；`Eb < 0` 表示 H 更偏向体相。

### 位错角度

`angles.csv` 里每个角度用 `(u, v)` 表示位错线方向：

```text
ξ = u[111] + v[11-2]
θ = atan2(√2 v, u)
```

`θ = -90°` 是纯刃，`θ = 0°` 是纯螺，其他是混合位错。`b = a0/2[111]` 固定不变；只是随着角度变化，它在新的 x/y/z 坐标系中的分量会变。

### 三类原子

LAMMPS 输入里统一使用：

```text
type 1 = 自由 Fe
type 2 = H
type 3 = 固定的外壳 Fe
```

无氢基线里，圆柱半径 50 Å 以内是自由 Fe，50–60 Å 是固定外壳，60 Å 以外删除。H 阶段不重新切割，只读取已经切好的 `relaxed0_ref.data`，插入一个 H。

### 本地和超算的分工

```text
本地：Atomsk 建模、find_sites、split_sites、collect_max、画图
超算：LAMMPS 计算（reference、baseline、H 批量）
```

本地 Python 需要 numpy/scipy；超算上的 H 批量 Worker 现在改用 `hpc/run_chunk.sh`，只用 bash/awk/sed，不依赖 Python。

## 2. 数据怎么流动

```text
angles.csv
   │
   ├─ geometry.py ───────────► 角度、盒子、位错芯位置、b 分量
   ├─ rotate_cij.py ─────────► 每个角度的 Cij_<id>.txt
   │
make_cases.py
   │ 生成 baseline/<id>/ 输入
   ▼
Atomsk 生成 model.lmp
   │
main_noH.in → relaxed0_ref.data + Edis.txt
   │
find_sites.py → withH/<id>/sites.csv
   │
split_sites.py → chunks/ + hpc/tasklist.csv
   │
超算 H：run_chunk.sh → withH/<id>/results/chunk_*.csv
   │
collect_max.py → analysis/summary_max.csv
   │
plot_max_vs_theta.py → 最大 Eb 随角度变化图
```

## 3. 推荐阅读顺序

### 第一步：先看 `README.md` 和 `angles.csv`

[README.md](../README.md) 是总流程；[angles.csv](../angles.csv) 是 16 个角度的清单。先确认你能说出：

- 16 个角度分别是什么；
- 为什么 z 方向要取最短周期；
- 为什么需要固定外壳。

### 第二步：读 `geometry.py`

文件：[geometry.py](../common/tools/geometry.py)

重点函数：

```python
bcc_shortest_period(direction)
axes_from_uv(u, v)
b_components(a0, x, y, z)
make_geometry(case_id, u, v)
```

`bcc_shortest_period` 里的规则是：

```python
factor = 2.0 if all(abs(x) % 2 == 1 for x in d) else 1.0
```

意思是：约化后的方向三个分量全是奇数时，BCC 最短平移是半个周期；否则是一个完整周期。

`axes_from_uv` 里：

```python
z = primitive((u + v, u + v, u - 2 * v))
y = (1, -1, 0)
x = primitive(cross(y, z))
```

`y` 是滑移面法向，`z` 是位错线，`x = y × z` 保证右手系。

`b_components` 把 `b = a0/2[111]` 投影到新坐标轴：

```python
bc = (a0 / 2, a0 / 2, a0 / 2)
return dot(bc, ux), dot(bc, uy), dot(bc, uz)
```

对混合位错来说，新坐标系里 `by = 0`，所以 b 只落在 x-z 平面内。`bx` 是刃分量，`bz` 是螺分量。

你可以在本地运行：

```powershell
python common/tools/geometry.py
```

### 第三步：读 `rotate_cij.py`

文件：[rotate_cij.py](../common/tools/rotate_cij.py)

这部分解决“弹性张量怎么跟着坐标系旋转”。

核心是 Voigt 记号的转换：

```python
VOIGT = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
```

`cij_to_tensor` 把 6×6 的 Voigt 矩阵展开成 3×3×3×3 的四阶张量，`rotate_cij` 用 `einsum` 做四阶旋转：

```python
Tp = np.einsum("ip,jq,kr,ls,pqrs->ijkl", R, R, R, R, T)
```

`--validate` 会把基础 Cij 旋转到旧的 111-110 坐标系，再和旧的 `Cij_111_1-10_11-2.txt` 比较，验证数值是否正确。

### 第四步：读模板

目录：[common/templates](../common/templates)

先读这几个：

- `geometry.in.tpl`：每个角度运行时计算周期、盒子、芯位置、b 分量；
- `build.in.tpl`：调用 Atomsk 的 `mixed` 模式；
- `minimize_noH.in`：切割圆柱、设固定层、做最小化、写 `relaxed0_ref.data`；
- `minimize_H.in.tpl`：在已弛豫结构上插入一个 H，再最小化。

这里需要注意：`geometry.in` 不是“死数字”，而是把方向变量交给 LAMMPS 表达式动态算出来。这样角度和 b 分量不会在多个地方重复写死。

### 第五步：读 `make_cases.py`、`make_models.py`

- [make_cases.py](../common/tools/make_cases.py)：读 16 个角度，复制模板，生成 `baseline/<id>/`、`withH/<id>/` 和 `Cij_<id>.txt`；
- [make_models.py](../common/tools/make_models.py)：在本地调用 LAMMPS，再由 LAMMPS 的 `shell atomsk` 生成 `model.lmp`。

看 `make_cases.py` 时只需要抓住两件事：模板里的占位符替换，以及 Cij 的旋转。

### 第六步：读 `find_sites.py`

文件：[find_sites.py](../common/tools/find_sites.py)

这个脚本是在 6 Å 范围内找 T/O 间隙位。核心逻辑在 `find_sites()`：

1. 读取 `relaxed0_ref.data` 的原子坐标和类型；
2. 只保留 Fe（`types != 2`）；
3. 取芯附近 `r_xy < 16 Å` 的原子；
4. 沿 z 复制 ±Lz 图像，构造 Voronoi；
5. 顶点 → T 位；四面体面心 → O 位；
6. 用最近 Fe 距离筛选：

```text
T 位：1.40–1.80 Å
O 位：1.30–1.60 Å
O 面最近原子对距离：2.5–3.2 Å
```

7. 用 0.3 Å 阈值去重，并按 `pz` 做周期性去重；
8. 输出 `withH/<id>/sites.csv`。

一个容易混淆的点：Voronoi 的 z 方向周期用了整个盒子 `Lz`，而最终去重时用最短周期 `pz`。这是为了正确处理超胞里多个原始周期的重复位点。

### 第七步：读 H 执行部分

本地小样本：[run_site.py](../common/tools/run_site.py)

它做的是：复制 H 输入模板，把坐标填进 `minimize_H.in`，在临时目录运行 LAMMPS，从 `E.txt` 读取 `E_DIS_H`，并从 `relaxed0_H.dump` 读取弛豫后的 H 最终坐标 `x_H,y_H,z_H`。

超算批量：[hpc/run_chunk.sh](../hpc/run_chunk.sh)

它用 bash 读 chunk CSV，对每个位点：

- 建临时目录；
- 软链接势函数和 `relaxed0_ref.data`；
- `sed` 填入 H 坐标；
- 执行 LAMMPS；
- `awk` 取 `E.txt` 里的能量，并从 `relaxed0_H.dump` 取弛豫后的 H 坐标；
- 把结果追加到 `results/chunk_*.csv`。

结果表中的 `x,y,z` 是插氢前候选位点，`x_H,y_H,z_H` 是弛豫后的最终坐标。**画图和汇总只能使用后者。**

所以 HPC 的 H 阶段不需要 Python。具体入口在 [hpc/h_sites.slurm](../hpc/h_sites.slurm)。

### 第八步：读汇总

文件：[collect_max.py](../common/tools/collect_max.py)

这个脚本把三部分拼起来：

```text
baseline/<id>/Edis.txt
withH/<id>/results/chunk_*.csv
reference/energies.json
```

然后按下面的公式计算每个位点：

```python
eb = (ebulk_h - ebulk) - (e_dis_h - edis)
r_final = sqrt((x_H - xdis)**2 + (y_H - ydis)**2)
```

最后取每个角度最大值，写到 `analysis/summary_max.csv`。最大位点坐标列是 `max_x_H,max_y_H,max_z_H`，对应半径是 `max_r_final`。`r_final` 只在本地由最终 H 坐标计算，不写回 HPC 原始结果。

### 第九步：读校验脚本

文件：[check_cases.py](../common/tools/check_cases.py)

它检查：

- 坐标轴是否正交、右手；
- |b| 是否等于 `a0√3/2`；
- Cij 是否对称、正定、与旋转结果一致；
- `model.lmp` 盒子是否和几何一致；
- 基线的固定壳半径是否在 50–60 Å；
- 是否有 H 误混入无氢基线；
- 站点半径和最近 Fe 距离是否合理。

## 4. 建议你亲手做的几个小实验

### 看 16 个角度的几何表

```powershell
python common/tools/export_geometry.py
```

打开 `analysis/geometry_table.csv`，检查：

- `theta_deg`；
- `zcell` 和 `zbox`；
- `bx`、`by`、`bz`。

### 看一个数据文件的结构

```powershell
Get-Content baseline\u2_v1\relaxed0_ref.data -TotalCount 25
```

你会看到：

```text
20385 atoms
3 atom types
Atoms # atomic
id type x y z ix iy iz
```

### 读 `withH/u2_v1/sites.csv`

看表头：

```text
kind,idx,x,y,z,nearest_Fe_A,r_core_A
```

`kind=T/O` 是间隙类型；`r_core_A` 是到芯的距离；`idx` 是该类型内部的编号。

### 看 H 结果文件

```csv
angle,kind,idx,x,y,z,E_dis_H,status,x_H,y_H,z_H
```

`status=ok` 才会计入最终结果；`x_H,y_H,z_H` 是弛豫后的 H 最终坐标。旧结果（没有 `x_H`）已归档到 `withH/<id>/results_pre_relaxed/`，不能用于出图。

## 5. 常见报错对照

- `C_INCLUDE_PATH: unbound variable`：旧的 `env.sh` 在 `set -u` 下加载站点环境导致。现在 `hpc/env.sh` 已在加载时临时关闭 `-u`。
- `Reason=Resources`：没有空闲节点；不是脚本错误。
- `Nodes required ... reserved for higher priority partitions`：节点被更高优先级分区或正在运行的作业占用。
- `squeue` 里找不到作业：`squeue` 只显示未完成作业，失败的作业已经结束；用 `sacct -j <jobid>` 查状态。
- `E.txt` 不存在：H 的 LAMMPS 没跑完，看 `logs/*.err` 或临时目录里的 `lammps.out`。
- `relaxed0_H.dump` 不存在或结果缺少 `x_H`：没有保存弛豫后的 H 坐标，该点会被记为 `status=fail`，不能用于出图。

## 6. 建议的调试顺序

```text
1. check_cases.py --stage geometry
2. make_models.py 的盒子和原子数
3. baseline 的 Edis.txt + relaxed0_ref.data
4. find_sites 的位点数量和最近 Fe 距离
5. 单个 H 位点的 E.txt 和 relaxed0_H.dump
6. 一个 chunk 的 results
7. collect_max.py
8. plot_max_vs_theta.py
```

先保证每一步有一个直观的物理量可以检查，不要只看“程序有没有报错”。
