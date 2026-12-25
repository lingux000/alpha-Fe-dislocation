"""
geometry.py —— 混合位错算例的几何与尺寸参数。

输入： angles.csv 中的 (u, v)
输出：
  θ, 新坐标系 x/y/z, 最短晶格周期 px/py/pz,
  Nz, xcell/ycell/zcell, 盒子尺寸, 位错芯位置, b 分量。

约定：
  b = a0/2 [111]
  滑移面法向 n = [1 -1 0]
  位错线 z = u[111] + v[11-2]
  新 x 轴 = y × z
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass, asdict
from pathlib import Path

A0 = 2.8553
LXY = 140.0 #盒子xy方向的尺寸
LZ_TARGET = 20.0 #盒子z方向的目标尺寸


def gcd3(v):
    """"gcd()用来计算整数的最大公约数，返回这个公约数"""
    a, b, c = (abs(int(x)) for x in v)
    return math.gcd(math.gcd(a, b), c)


def primitive(v):
    """返回整数向量 v 的约化形式"""
    g = gcd3(v)
    if g == 0:
        raise ValueError(f"zero direction: {v}")
    return tuple(int(x) // g for x in v)


def cross(a, b):
    """计算两个三维向量的叉积"""
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(v):
    """计算三维向量的模长"""
    return math.sqrt(sum(int(x) ** 2 for x in v))


def bcc_shortest_period(direction, a0=A0):
    """沿一个已约化向量方向的最短 BCC 晶格平移长度（周期性重复距离）"""
    d = primitive(direction)
    # 如果 d 的三个分量都是奇数，走一半晶向到体心，则周期长度为 a0 * |d| / 2，否则为 a0 * |d|
    factor = 2.0 if all(abs(x) % 2 == 1 for x in d) else 1.0
    return a0 * norm(d) / factor


def axes_from_uv(u: int, v: int):
    """合成z轴,定义y轴,生成x轴分量。"""
    z = primitive((u + v, u + v, u - 2 * v))
    y = (1, -1, 0)
    x = primitive(cross(y, z))
    return x, y, z


def unit(v):
    n = norm(v)
    return tuple(float(x) / n for x in v)


def b_components(a0, x, y, z):
    """柏式矢量 b = a0/2 [111] 在新坐标轴上的分量。"""
    ux, uy, uz = unit(x), unit(y), unit(z)
    bc = (a0 / 2.0, a0 / 2.0, a0 / 2.0)
    dot = lambda a, b: sum(i * j for i, j in zip(a, b))
    return dot(bc, ux), dot(bc, uy), dot(bc, uz)


@dataclass
class CaseGeometry:
    id: str
    u: int
    v: int
    theta_deg: float
    x1: int
    x2: int
    x3: int
    y1: int
    y2: int
    y3: int
    z1: int
    z2: int
    z3: int
    px: float
    py: float
    pz: float
    xcell: int
    ycell: int
    zcell: int
    xbox: float
    ybox: float
    zbox: float
    xdis: float
    ydis: float
    bx: float
    by: float
    bz: float
    cij_file: str

    def to_dict(self):
        return asdict(self)


def make_geometry(case_id, u, v, a0=A0):
    u, v = int(u), int(v)
    theta = math.degrees(math.atan2(math.sqrt(2.0) * v, u))
    x, y, z = axes_from_uv(u, v)
    px = bcc_shortest_period(x, a0)
    py = bcc_shortest_period(y, a0)
    pz = bcc_shortest_period(z, a0)
    xcell = math.ceil(LXY / px)
    ycell = math.ceil(LXY / py)
    zcell = max(1, round(LZ_TARGET / pz))
    xbox = px * xcell
    ybox = py * ycell
    zbox = pz * zcell
    # 保持原坐标轴；芯偏移取负号，使物理芯位置与导师 111screw 的 +0.005 一致
    xdis = xbox / 2.0 - px * 0.005
    ydis = ybox / 2.0 - py * 0.005
    bx, by, bz = b_components(a0, x, y, z)
    return CaseGeometry(
        id=str(case_id), u=u, v=v, theta_deg=theta,
        x1=x[0], x2=x[1], x3=x[2],
        y1=y[0], y2=y[1], y3=y[2],
        z1=z[0], z2=z[1], z3=z[2],
        px=px, py=py, pz=pz,
        xcell=xcell, ycell=ycell, zcell=zcell,
        xbox=xbox, ybox=ybox, zbox=zbox,
        xdis=xdis, ydis=ydis, bx=bx, by=by, bz=bz,
        cij_file=f"Cij_{case_id}.txt",
    )


def read_angles(path):
    rows = []
    with open(path, newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            rows.append((row["id"].strip(), int(row["u"]), int(row["v"])))
    return rows


def all_geometries(angles_path):
    return [make_geometry(cid, u, v) for cid, u, v in read_angles(angles_path)]


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    for g in all_geometries(root / "angles.csv"):
        print(f"{g.id}  u={g.u:2d} v={g.v:2d}  theta={g.theta_deg:7.2f}  "
              f"x={g.x1},{g.x2},{g.x3}  z={g.z1},{g.z2},{g.z3}  "
              f"p=({g.px:.4f},{g.py:.4f},{g.pz:.4f})  "
              f"cell=({g.xcell},{g.ycell},{g.zcell})  "
              f"box=({g.xbox:.2f},{g.ybox:.2f},{g.zbox:.2f})  "
              f"b=({g.bx:.5f},{g.by:.5f},{g.bz:.5f})")
