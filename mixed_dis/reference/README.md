# 体相参考能量

这是无位错 Fe 和 Fe+H 两个 2000 原子参考算例，用于结合能公式中的

```text
EBULK, EBULK_H
```

当前 `energies.json` 已经用超算 LAMMPS 重算，并标记为 `cluster_recomputed`。

正式 H 批量之前，建议在超算上用与 baseline/H 相同的

```text
/public/software/lammps-2Aug2023-openmpi/env.sh
```

重新运行：

```text
reference/Fe_base/main.in
reference/Fe_base_H/main.in
```

分别得到 `Ebulk.txt`、`Ebulk_H.txt`，然后在本地项目根目录执行：

```powershell
python common/tools/build_reference_energies.py
```

这样公式中的四个能量

```text
Ebulk, Ebulk+H, Edis, Edis+H
```

都来自同一版本 LAMMPS 和同一势函数。
