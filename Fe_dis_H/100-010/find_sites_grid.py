"""
find_sites_grid.py —— Voronoi 找位点 + 远场 (r, θ) 分层抽样

分工：
    r <= R_INNER          : 芯区，全部保留（不做抽样）
    R_INNER < r <= R_FIND : 远场，按固定分辨率分格
                            径向每 RING_WIDTH 一个环、角向每 SECTOR_ANGLE 度一个扇区，
                            T 位、O 位分别分层；每格取“离格心最近”的候选点。
                            抽中率 = 1 / 该格内候选点数（即格子越密抽中概率越低）。

参数由“分辨率”直接给定（不再人为指定总点数），位点数由几何自然决定：
    径向分辨率 RING_WIDTH (Å)  ≤ 近邻位点间距量级(~1-2 Å)
    角向分辨率 SECTOR_ANGLE (°) 保证内圈弧长 ≈ 1 个位点间距
    输出列 weight 记录该格候选点数（Horvitz-Thompson 权重）：
        对整个远场估计“全体位点的平均 Eb”时，用 sum(Eb*weight)/sum(weight)；
        只画 (x,y) 分布图时不加权。

输出：
    sites.csv            采样后的位点（run_batch.py 直接读取）
    sites_r8_backup.csv  运行前若已有 sites.csv 则先备份
运行：
    python find_sites_grid.py
"""
import math
import os
import shutil

import numpy as np
from scipy.spatial import Voronoi

import config as cfg

BASE = str(cfg.BASE)
DUMP = os.path.join(BASE, "relaxed0_ref.lmp")
OUT = os.path.join(BASE, "sites.csv")
BACKUP = os.path.join(BASE, f"sites_r{cfg.R_INNER:g}_backup.csv")

CORE_X, CORE_Y = cfg.CORE_X, cfg.CORE_Y
R_FIND = cfg.R_FIND
R_CLUSTER = cfg.R_CLUSTER
R_INNER = cfg.R_INNER
RING_WIDTH = cfg.RING_WIDTH
SECTOR_ANGLE = cfg.SECTOR_ANGLE


def read_dump(path):
    """读 LAMMPS dump（write_dump 的 custom 格式），返回盒子尺寸、坐标、原子类型。"""
    lines = open(path, encoding="ascii", errors="ignore").read().splitlines()
    xlo, xhi = map(float, lines[5].split())
    ylo, yhi = map(float, lines[6].split())
    zlo, zhi = map(float, lines[7].split())
    labels = lines[8].split()[2:]
    n = int(lines[3])
    rows = [l.split() for l in lines[9:9 + n]]
    col = {name: k for k, name in enumerate(labels)}
    xyz = np.zeros((n, 3))
    types = np.zeros(n, dtype=int)
    for i, r in enumerate(rows):
        xyz[i] = (xlo + float(r[col["xs"]]) * (xhi - xlo),
                  ylo + float(r[col["ys"]]) * (yhi - ylo),
                  zlo + float(r[col["zs"]]) * (zhi - zlo))
        types[i] = int(r[col["type"]])
    return (xhi - xlo, yhi - ylo, zhi - zlo), xyz, types


def main():
    (Lx, Ly, Lz), xyz, types = read_dump(DUMP)
    Fe = xyz[types != 2]
    print(f"读入 Fe 原子 {len(Fe)} 个，盒子 {Lx:.2f} x {Ly:.2f} x {Lz:.2f} Å")

    # ---- Voronoi（与 find_sites_vor.py 相同）----
    r_xy = np.hypot(Fe[:, 0] - CORE_X, Fe[:, 1] - CORE_Y)
    cluster = Fe[r_xy < R_CLUSTER]
    pts = np.vstack([cluster, cluster + [0, 0, Lz], cluster - [0, 0, Lz]])
    vor = Voronoi(pts, qhull_options="Qbb Qc Qz")

    def nearest_fe(p):
        dx = Fe[:, 0] - p[0]
        dy = Fe[:, 1] - p[1]
        dz = Fe[:, 2] - p[2]
        dx -= Lx * np.round(dx / Lx)
        dy -= Ly * np.round(dy / Ly)
        dz -= Lz * np.round(dz / Lz)
        return float(np.min(np.sqrt(dx * dx + dy * dy + dz * dz)))

    def in_range(p):
        return np.hypot(p[0] - CORE_X, p[1] - CORE_Y) < R_FIND

    T = []
    for v in vor.vertices:
        if in_range(v):
            d = nearest_fe(v)
            if 1.40 <= d <= 1.80:
                T.append((v[0], v[1], v[2] % Lz, d))

    O = []
    for face, pair in zip(vor.ridge_vertices, vor.ridge_points):
        if -1 in face or len(face) != 4:
            continue
        c = vor.vertices[face].mean(axis=0)
        if not in_range(c):
            continue
        if not (2.5 <= np.linalg.norm(pts[pair[0]] - pts[pair[1]]) <= 3.2):
            continue
        d = nearest_fe(c)
        if 1.30 <= d <= 1.60:
            O.append((c[0], c[1], c[2] % Lz, d))

    def dedupe(sites, tol=0.3):
        out = []
        for s in sites:
            dup = False
            for o in out:
                dx = s[0] - o[0]
                dy = s[1] - o[1]
                dz = s[2] - o[2]
                dx -= Lx * round(dx / Lx)
                dy -= Ly * round(dy / Ly)
                dz -= Lz * round(dz / Lz)
                if dx * dx + dy * dy + dz * dz <= tol * tol:
                    dup = True
                    break
            if not dup:
                out.append(s)
        return out

    T, O = dedupe(T), dedupe(O)

    # ---- 分层抽样 ----
    n_sectors = int(round(360.0 / SECTOR_ANGLE))
    dth = 2 * math.pi / n_sectors
    n_rings = int(math.ceil((R_FIND - R_INNER) / RING_WIDTH))

    final = []          # (kind, x, y, z, d, r_core, sampled, weight)
    for kind, sites in (("T", T), ("O", O)):
        inner, buckets = [], {}
        for (x, y, z, d) in sites:
            r = math.hypot(x - CORE_X, y - CORE_Y)
            if r <= R_INNER:
                inner.append((kind, x, y, z, d, r, "full", 1))
                continue
            th = math.atan2(y - CORE_Y, x - CORE_X) % (2 * math.pi)
            k = int((r - R_INNER) / RING_WIDTH)
            j = int(th / dth)
            buckets.setdefault((k, j), []).append((x, y, z, d, r, th))
        final.extend(inner)
        for (k, j), lst in buckets.items():
            r_mid = R_INNER + (k + 0.5) * RING_WIDTH
            th_mid = (j + 0.5) * dth

            def metric(c):
                dth_r = (c[5] - th_mid + math.pi) % (2 * math.pi) - math.pi
                return (c[4] - r_mid) ** 2 + (r_mid * dth_r) ** 2

            x, y, z, d, r, th = min(lst, key=metric)
            final.append((kind, x, y, z, d, r, "grid", len(lst)))

    # ---- 备份并输出 ----
    if os.path.exists(OUT) and not os.path.exists(BACKUP):
        shutil.copyfile(OUT, BACKUP)
        print(f"已把旧的 sites.csv 备份为 {os.path.basename(BACKUP)}")

    with open(OUT, "w", encoding="utf-8-sig") as f:
        f.write("kind,idx,x,y,z,nearest_Fe_A,r_core_A,sampled,weight\n")
        for kind in ("T", "O"):
            rows = sorted([c for c in final if c[0] == kind], key=lambda c: c[5])
            for i, (k, x, y, z, d, r, tag, w) in enumerate(rows):
                f.write(f"{kind},{i},{x:.6f},{y:.6f},{z:.6f},{d:.4f},{r:.4f},{tag},{w}\n")

    inner_n = sum(1 for c in final if c[6] == "full")
    outer_n = sum(1 for c in final if c[6] == "grid")
    cand_outer = sum(1 for c in final if c[6] == "grid")
    print(f"Voronoi 候选：T {len(T)}，O {len(O)}")
    print(f"分辨率：径向 {RING_WIDTH} Å × {n_rings} 环，角向 {SECTOR_ANGLE}° × {n_sectors} 扇区；"
          f"芯区(r<={R_INNER:.0f} Å)全保留 {inner_n} 个，远场抽样 {outer_n} 个")
    for kind in ("T", "O"):
        ni = sum(1 for c in final if c[0] == kind and c[6] == "full")
        no = sum(1 for c in final if c[0] == kind and c[6] == "grid")
        print(f"  {kind}: 芯区 {ni} + 远场抽样 {no}")
    print(f"写出 {OUT}，共 {len(final)} 行")
    print("提示：run_batch.py 读 sites.csv；若之前已有 results.csv，"
          "改过范围后先改名，避免 idx 对不上。")


if __name__ == "__main__":
    main()
