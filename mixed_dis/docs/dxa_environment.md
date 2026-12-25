# DXA 自动化环境说明（Anaconda 3.17.2 统一版）

记录日期：2026-12-24

本文记录 `run_dxa_export.py` / `update_core_from_dxa.py` 这套 DXA 自动化实际使用的软件、
安装来源和版本。目标：`xc/yc` 的数据来源可追溯、可复现，并与手工 OVITO GUI 版本一致。

## 1. 实际使用的解释器和安装目录

| 项目 | 值 |
|---|---|
| 操作系统 | Windows 11（10.0.26300） |
| Anaconda 安装 | `D:\anaconda` |
| 使用的环境 | base（不使用 venv） |
| 解释器 | `D:\anaconda\python.exe` |
| Python 版本 | **3.13.18**（Anaconda build，64-bit AMD64） |
| pip | **26.2.2** |

## 2. 版本号（统一到 OVITO 3.17.2）

| 组件 | 版本 | 安装位置 |
|---|---:|---|
| ovito（PyPI 包，含 DXA） | **3.17.2** | `D:\anaconda\Lib\site-packages\ovito` |
| OVITO Basic GUI | **3.17.2** | `D:\Program Files\OVITO Basic\ovito.exe` |
| PySide6-Essentials | **6.12.1** | `D:\anaconda\Lib\site-packages` |
| shiboken6 | **6.12.1** | `D:\anaconda\Lib\site-packages` |
| traits | **7.3.0** | `D:\anaconda\Lib\site-packages` |
| numpy | **2.5.5** | Anaconda base |
| scipy | **1.18.1** | Anaconda base |
| matplotlib | **3.11.2** | Anaconda base |

现在自动化 Python 包和 GUI 都是 **OVITO 3.17.2**，版本已统一。

## 3. 实际安装过程

使用从镜像站下载的本地 wheel，安装到 Anaconda base：

```powershell
# wheel 存放目录
D:\dsh-workspace\anaconda_ovito_wheels

# 依赖和 OVITO 3.17.2（--no-deps 避免 pip 自动改写 Anaconda 中已有包）
D:\anaconda\python.exe -m pip install --no-deps `
  D:\dsh-workspace\anaconda_ovito_wheels\shiboken6-6.12.1-cp310-abi3-win_amd64.whl `
  D:\dsh-workspace\anaconda_ovito_wheels\pyside6_essentials-6.12.1-cp310-abi3-win_amd64.whl `
  D:\dsh-workspace\anaconda_ovito_wheels\traits-7.3.0-cp313-cp313-win_amd64.whl `
  D:\dsh-workspace\anaconda_ovito_wheels\ovito-3.17.2-cp313-cp313-win_amd64.whl
```

实际使用的 wheel 及 SHA256：

| wheel | 大小（bytes） | SHA256 |
|---|---:|---|
| `ovito-3.17.2-cp313-cp313-win_amd64.whl` | 94,567,582 | `0902FB368EA417A32D7E4CED375710874923B1034E75B39F9322AAB9881E692C` |
| `pyside6_essentials-6.12.1-cp310-abi3-win_amd64.whl` | 81,906,382 | `B5B31ABBF2D5C64E8B756D81B198744EF62B0A3C47F0E33CA87523FDD369A9EA` |
| `shiboken6-6.12.1-cp310-abi3-win_amd64.whl` | 1,284,082 | `2F1946526681A6B18C5CB9BC3DD40C30D1EB1E074D5AE092AB05ECDD9B50B8FF` |
| `traits-7.3.0-cp313-cp313-win_amd64.whl` | 5,037,268 | `DE4E4A586823BF23C06E506BC72148BB7392D13BA967612A657FE5564977B950` |

下载来源：清华 PyPI 镜像 / 阿里云 PyPI 镜像（镜像路径与 PyPI 文件一致）。

验证命令：

```powershell
D:\anaconda\python.exe -c "import ovito; print(ovito.version); from ovito.modifiers import DislocationAnalysisModifier; print('DXA ok')"
```

输出：

```text
(3, 17, 2)
DXA ok
```

### 已知提示

在 Anaconda 中用 pip 安装 OVITO 时，`import ovito` 会打印一条 `UserWarning`，
提示 PyPI 版 OVITO 可能与 Conda 环境存在 Qt 库冲突。当前环境实测可正常导入并运行 DXA；
如需完全消除该提示，可改用 OVITO 官方 Conda 通道安装（目前未采用）。

## 4. DXA 数据来源和规则

- 输入结构：`baseline/<id>/relaxed0_ref.data`（超算无氢 baseline 输出）。加氢模板
  `common/templates/load_relaxed.in` 里是 `read_data relaxed0_ref.data`，
  `hpc/run_chunk.sh` 也链接同一份 `.data`，所以 DXA 固定读 `.data`，不读 `.dump`；
- DXA 调用：`ovito.io.import_file` + `ovito.modifiers.DislocationAnalysisModifier`；
- 晶体结构：`DislocationAnalysisModifier.Lattice.BCC`；
- 其余为 OVITO 默认 DXA 参数；
- 输出表：`analysis/dxa/<id>_dxa.csv`，列名与 OVITO 数据检查器一致；
- 核心坐标规则：**取该行 Head/Tail 顶点坐标的 XY 平均值**；
- 精度：**保持 4 位小数**（导出表和 `case.json` 的 `xc/yc` 都按 4 位小数）；
- 当前每个角度只有一条位错线，暂不定义多线段策略。

脚本文件及 SHA256（当前版本）：

```text
common/tools/run_dxa_export.py
F0967F43F322053ACD57BC691FDF3E36B22101AC0D31F687A47CFE57A41A974F

common/tools/update_core_from_dxa.py
31E8C99E2A9491B9DBD4AEBCF1949E06447D53B40F8CD4F1BC6363C35EC5B111
```

## 5. 版本统一后的坐标变化

同一螺位错测试结构：

| OVITO 版本 | Head/Tail XY | `xc/yc` |
|---|---|---|
| 3.18.0（旧 venv） | `(72.2986, 70.0002)` | `(72.2986, 70.0002)` |
| **3.17.2（当前 Anaconda）** | `(72.3094, 69.9909)` | `(72.3094, 69.9909)` |

差约 `0.015 Å`。这解释了之前看到的芯坐标细微差别；现在统一采用 3.17.2 的结果。
16 个角度的 `geometry.py`/模板现在都已改为 `-0.005` 偏移；旧 `+0.005` 的 relaxed 输出、DXA 表、
`xc/yc`、sites/chunks/results 已清除。`u1_v0` 复用同模型测试的 baseline，DXA 结果为
`xc=72.3094, yc=69.9909`；其余 15 个角度需重跑 baseline 后再按同一流程生成 DXA 表和 `xc/yc`。

## 6. 运行方式

```powershell
D:\anaconda\python.exe common\tools\run_dxa_export.py --root . --angle <id>
python common\tools\update_core_from_dxa.py --root . --angle <id> --table analysis\dxa\<id>_dxa.csv
```

`find_sites.py`、`collect_max.py`、`plot_eb_landscape_mixed.py` 都优先读取 `case.json`
中的 `xc/yc`。
