# 把批量流水线迁移到其他位错算例

这份说明以 `Fe_dis_H\100-010\batch_100-010` 为样板，讲怎么把它套到
`100-011`、`111-110`、`100screw\H0_100`、`100screw\H0_110`、`111screw` 上。

## 0. 目录约定

```
MS\
├─ Fe_base\          无位错 Fe（Ebulk）
├─ Fe_base_H\        无位错 Fe + 1 个 H 在 T 位（Ebulk+H）
├─ Fe_dis\<case>\    位错弛豫基准（无氢）：init.in / build.in / minimize.in / main.in /
│                    relaxed0.lmp / log.lammps
└─ Fe_dis_H\<case>\  你的工作目录
   ├─ simple_<case>\        手工流程（一次一个位点）
   └─ batch_<case>\         批量流程（本说明的主角）
        ├─ init.in build.in main.in
        ├─ minimize_template.in
        ├─ find_sites.py
        ├─ run_batch.py
        ├─ T_site_log\   O_site_log\
        ├─ relaxed0_ref.lmp
        └─ sites.csv  results.csv  log_baseline.lammps
```

## 1. 先建好新算例的 batch 文件夹

```powershell
$case = "111-110"
$src  = "C:\Users\32805\Desktop\Fe_H\MS\Fe_dis\$case"
$dst  = "C:\Users\32805\Desktop\Fe_H\MS\Fe_dis_H\$case\batch_$case"
New-Item -ItemType Directory -Force -Path $dst, "$dst\T_site_log", "$dst\O_site_log" | Out-Null
Copy-Item "$src\init.in","$src\build.in","$src\main.in","$src\minimize.in","$src\*.txt" -Destination $dst -Force
Copy-Item "$src\PotentialB_Mod3_H3.fs" -Destination $dst -Force -ErrorAction SilentlyContinue
Copy-Item "$src\relaxed0.lmp" -Destination "$dst\relaxed0_ref.lmp" -Force
Copy-Item "$src\log.lammps" -Destination "$dst\log_baseline.lammps" -Force
# 模板脚本从 100-010 拷
Copy-Item "C:\Users\32805\Desktop\Fe_H\MS\Fe_dis_H\100-010\batch_100-010\find_sites.py" -Destination $dst -Force
Copy-Item "C:\Users\32805\Desktop\Fe_H\MS\Fe_dis_H\100-010\batch_100-010\run_batch.py" -Destination $dst -Force
```

## 2. 必须改的 5 处

| # | 文件 | 改什么 | 说明 |
|---|---|---|---|
| 1 | `minimize_template.in` | 把 `create_atoms` 那一行换成占位符 | 必须是 `create_atoms 2 single __X__ __Y__ __Z__ units box`（原来注释掉的 `#create_atoms 2 random 1 12345 rgadd` 删掉或替换） |
| 2 | `find_sites.py` | `DUMP`、`OUT` | 指向本算例的 `relaxed0_ref.lmp` 和 `sites.csv` |
| 3 | `find_sites.py` | `CORE_X, CORE_Y` | 本算例的位错芯 `xdis`、`ydis`（见第 3 节表） |
| 4 | `find_sites.py` | `R_FIND`、`R_CLUSTER` | 搜索半径；`R_CLUSTER = R_FIND + 8~10`，不要超过 140（壳层） |
| 5 | `run_batch.py` | `WORK`、`EDIS` | `WORK` 指向本算例；`EDIS` 用本算例基线能量（见第 3 节表） |

**不用改**：

- `run_batch.py` 的 `EBULK`、`E_BULK_H`：同一套 Fe–H 势，所有位错算例共用：
  `EBULK = -8025.96461068633`、`E_BULK_H = -8028.04249061087`；
- `main.in`、`build.in`、`relaxed0_ref.lmp` 的格式（不同算例的 `Lz` 会自动从 dump 读）；
- `T_site_log`、`O_site_log` 文件夹名（`run_batch.py` 里写死了这两个名字）。

**需要检查**：`init.in` 里的势文件路径。老师原文件里是 `C:\Users\32805\Desktop\MD\PotentialB_Mod3_H3.fs`（已不存在），
改成相对路径 `'PotentialB_Mod3_H3.fs'`（本文件夹里放了势文件就可以），或者改成
`C:\Users\32805\Desktop\Fe_H\PotentialB_Mod3_H3.fs`。

## 3. 六个算例的参数表

`xdis`/`ydis` 取自各算例 `log.lammps` 里 `variable xdis equal <数值>` 那行（`build.in` 算出来的结果）；
`Edis` 取自 `log.lammps` 里 `Energy initial, next-to-last, final` 的最后一个数。

| 算例 | xdis (Å) | ydis (Å) | 原子数 | Lz (Å) | Edis (eV) |
|---|---|---|---|---|---|
| `100-010` | 176.314775 | 176.314775 | 17 352 | 2.8553 | −69327.007755 |
| `100-011` | 176.314775 | 176.662674 | 24 526 | 4.038004 | −97965.82727* |
| `100screw\H0_100` | 176.314775 | 176.314775 | 17 352 | 2.8553 | −69326.125731 |
| `100screw\H0_110` | 176.662674 | 176.662674 | 17 324 | 2.8553 | −69213.898771 |
| `111-110` | 175.578490 | 175.673363 | 42 473 | 6.994028 | −169662.103503 |
| `111screw` | 178.382686 | 175.673363 | 15 025 | 2.472762 | −60032.030233 |

\* `100-011` 的 `log.lammps` 里 minimize 记录被一次中断的运行覆盖了，这个数是用 `relaxed0.lmp` 的
`c_Eatom` 逐原子求和得到的（已经在 `100-010` 上验证过求和 = log 终态能量）。

> 迁移时也可以直接看各算例 `build.in`：`xdis = xbox/2 + …`、`ydis = ybox/2 + …`，自己算一遍。

## 4. 运行

```powershell
cd C:\Users\32805\Desktop\Fe_H\MS\Fe_dis_H\<case>\batch_<case>
python find_sites.py        # 生成 sites.csv，先检查 T/O 数目是否合理
python run_batch.py 5       # 先算 5 个，看看 Eb 是否在合理范围（芯区 ~0.5 eV）
python run_batch.py         # 全部算完（可断点续跑）
python plot_eb_landscape.py # 出平面分布图（如该文件夹有这个脚本）
```

如果改了 `R_FIND` 重新生成 `sites.csv`，记得先把旧的 `results.csv` 改名或删掉——
`run_batch.py` 按 `(kind, idx)` 判断“已完成”，位点编号变了会错误跳过。

## 5. 注意事项

- **CORE 不能照抄**：不同位错的 `xdis`/`ydis` 不同（见上表），抄错会把搜索圆画偏；
- **EDIS 必须是该算例自己的**，否则 Eb 整体偏移一个常数；
- **换势函数时** `EBULK`、`E_BULK_H` 也要用新的 `Fe_base`、`Fe_base_H` 重算；
- `111-110` 有 42 473 个原子，比 `100-010` 慢很多，建议先把 `R_FIND` 设小（如 8–10）试跑；
- `find_sites.py` 会自动从 `relaxed0_ref.lmp` 的文件头读取盒子尺寸（包括 `Lz`），不同算例的周期厚度不同也没关系；
- 如果某算例的 `minimize.in` 里有额外的 `compute`（如 `100-011` 多了 `compute str`、`compute voro`），
  生成 `minimize_template.in` 时保留它们即可，只需替换 `create_atoms` 那一行。
