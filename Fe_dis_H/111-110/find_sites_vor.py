"""
find_sites_vor.py —— 用 Voronoi 剖分找出位错芯附近可以放氢的 T 位和 O 位（芯区全枚举）

用法：在本目录直接运行
    python find_sites_vor.py
输出：
    sites.csv   ——  每个候选位点一行：kind(T/O), x, y, z, 最近 Fe 距离
参数全部来自 config.py。
原理（Taketomi 2008）：
    - T 位 = Voronoi 多面体的顶点（到 4 个 Fe 距离相等）
    - O 位 = Voronoi 多面体方形面的中心（该面对应的 2 个 Fe 是次近邻，间距约 a）
说明：
    位错芯已经畸变，严格意义上的 T/O 对称点不存在，这里只是用 Voronoi 规则
    在“畸变后的实际坐标”上生成候选点；到底稳不稳定，要靠后面 minimize 后的能量判断。
"""

import os

import numpy as np
from scipy.spatial import Voronoi

import config as cfg

# 全部参数来自 config.py；这个脚本只找芯区（r <= R_INNER）的位点
BASE = str(cfg.BASE)
DUMP = os.path.join(BASE, "relaxed0_ref.lmp")
OUT = os.path.join(BASE, "sites.csv")
CORE_X, CORE_Y = cfg.CORE_X, cfg.CORE_Y
R_FIND = cfg.R_INNER
R_CLUSTER = cfg.R_INNER + 10.0


def read_dump(path):
    """读 LAMMPS 的 dump 文件（write_dump 输出的 custom 格式），返回盒子尺寸和原子坐标。"""
    lines = open(path, encoding="ascii", errors="ignore").read().splitlines()
    # 盒子尺寸：第 6-8 行
    xlo, xhi = map(float, lines[5].split())
    ylo, yhi = map(float, lines[6].split())
    zlo, zhi = map(float, lines[7].split())
    labels = lines[8].split()[2:]          # 例如 mass type xs ys zs c_Eatom
    n = int(lines[3])                       # 原子数
    rows = [l.split() for l in lines[9:9 + n]]
    col = {name: k for k, name in enumerate(labels)}

    xyz = np.zeros((n, 3))
    types = np.zeros(n, dtype=int)
    for i, r in enumerate(rows):
        # xs/ys/zs 是归一化坐标（0~1），乘以盒子长度就是真实坐标
        xyz[i] = (xlo + float(r[col["xs"]]) * (xhi - xlo),
                  ylo + float(r[col["ys"]]) * (yhi - ylo),
                  zlo + float(r[col["zs"]]) * (zhi - zlo))
        types[i] = int(r[col["type"]])
    return (xhi - xlo, yhi - ylo, zhi - zlo), xyz, types


def main():
    (Lx, Ly, Lz), xyz, types = read_dump(DUMP)
    Fe = xyz[types != 2]                    # type 2 是 H，这里只取 Fe
    print(f"读入 Fe 原子 {len(Fe)} 个，盒子 {Lx:.2f} x {Ly:.2f} x {Lz:.2f} Å")

    # 1) 只取芯区附近的 Fe 原子（远处原子对芯区 Voronoi 没有影响）
    r_xy = np.hypot(Fe[:, 0] - CORE_X, Fe[:, 1] - CORE_Y)
    cluster = Fe[r_xy < R_CLUSTER]

    # 2) 盒子在 z 方向是周期的，但薄片只有 1 个周期，所以把上下两个周期像也加进来
    pts = np.vstack([cluster, cluster + [0, 0, Lz], cluster - [0, 0, Lz]])

    # 3) 做 Voronoi 剖分
    vor = Voronoi(pts, qhull_options="Qbb Qc Qz")

    def nearest_fe(p):
        """p 到最近 Fe 的距离（考虑 x,y,z 三个方向的周期性）"""
        dx = Fe[:, 0] - p[0]
        dy = Fe[:, 1] - p[1]
        dz = Fe[:, 2] - p[2]
        dx -= Lx * np.round(dx / Lx)
        dy -= Ly * np.round(dy / Ly)
        dz -= Lz * np.round(dz / Lz)
        return float(np.min(np.sqrt(dx * dx + dy * dy + dz * dz)))

    def in_core(p):
        return np.hypot(p[0] - CORE_X, p[1] - CORE_Y) < R_FIND

    # 4) T 位：Voronoi 顶点，且最近 Fe 距离在 1.4~1.8 Å（完美 bcc 里是 1.596 Å）
    T = []
    for v in vor.vertices:
        if in_core(v) and 1.40 <= nearest_fe(v) <= 1.80:
            T.append((v[0], v[1], v[2] % Lz, nearest_fe(v)))

    # 5) O 位：4 个顶点组成的面，其中心即 O 位；该面对应的 2 个 Fe 间距应约等于 a
    O = []
    for face, pair in zip(vor.ridge_vertices, vor.ridge_points):
        if -1 in face or len(face) != 4:      # 只要封闭的四边形面
            continue
        center = vor.vertices[face].mean(axis=0)   # 面中心
        if not in_core(center):
            continue
        d_pair = np.linalg.norm(pts[pair[0]] - pts[pair[1]])
        if not (2.5 <= d_pair <= 3.2):        # 两个 Fe 是〈100〉次近邻
            continue
        d = nearest_fe(center)
        if 1.30 <= d <= 1.60:
            O.append((center[0], center[1], center[2] % Lz, d))

    def dedupe(sites, tol=0.3):
        """去掉彼此太近的重复点（x、y、z 三个方向都按周期性取最小镜像距离）"""
        out = []
        for s in sites:
            dup = False
            for o in out:
                dx = s[0] - o[0]
                dy = s[1] - o[1]
                dz = s[2] - o[2]
                dx -= Lx * round(dx / Lx)   # 周期最小镜像
                dy -= Ly * round(dy / Ly)
                dz -= Lz * round(dz / Lz)
                if dx * dx + dy * dy + dz * dz <= tol * tol:
                    dup = True
                    break
            if not dup:
                out.append(s)
        return out

    T, O = dedupe(T), dedupe(O)

    # 6) 写出 csv，按到芯的距离排序
    with open(OUT, "w", encoding="utf-8-sig") as f:
        f.write("kind,idx,x,y,z,nearest_Fe_A,r_core_A\n")
        for kind, sites in (("T", T), ("O", O)):
            sites.sort(key=lambda s: np.hypot(s[0] - CORE_X, s[1] - CORE_Y))
            for i, (x, y, z, d) in enumerate(sites):
                f.write(f"{kind},{i},{x:.6f},{y:.6f},{z:.6f},{d:.4f},"
                        f"{np.hypot(x - CORE_X, y - CORE_Y):.4f}\n")

    print(f"找到 T 位 {len(T)} 个，O 位 {len(O)} 个 -> {OUT}")
    if T:
        x, y, z, d = T[0]
        print("\n最靠近芯的一个 T 位坐标：")
        print(f"  {x:.4f}  {y:.4f}  {z:.4f}   (最近 Fe {d:.3f} Å)")
        print("可以把它填进 minimize.in 的：")
        print(f"  create_atoms 2 single {x:.4f} {y:.4f} {z:.4f} units box")


if __name__ == "__main__":
    main()
