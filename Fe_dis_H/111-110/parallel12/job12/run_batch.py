"""
run_batch.py —— 批量版：把 simple 的那一次运行，重复 N 次

每个位点做的事情和 simple 一样：
    1) 把 sites.csv 里这一行的坐标填进 minimize.in 的 create_atoms 行
    2) mpiexec -n NPROC lmp -in main.in
    3) 从 LAMMPS 输出里读出 minimize 的最终能量，算 Eb
    4) 从 relaxed0.lmp 里读出弛豫后 H 的坐标，算 r_final（到芯的距离）

分工：
    LAMMPS 负责建模/插氢/最小化（真正的计算）
    Python 只负责：换一行坐标、调用 mpiexec、读能量和 H 坐标、汇总 results.csv

说明：
    - 不再写 T_site_log / O_site_log 日志（-log none，只从 stdout 读能量）
    - 结果列：kind,idx,x,y,z,r_core,nn_dist,E_dis_H,Eb,status,x_H,y_H,z_H,r_final
      x,y,z,r_core 是插氢前的候选位点；x_H,y_H,z_H,r_final 是弛豫后 H 的位置
    - 每个位点都会覆盖 relaxed0.lmp，所以 H 坐标在跑完后立刻读取

用法：
    python run_batch.py         # 批量跑（可断点续跑）
    python run_batch.py 5       # 只跑前 5 个
"""

import csv
import os
import re
import subprocess
import sys
import time

WORK = r"C:\Users\32805\Desktop\Fe_H\MS\Fe_dis_H\111-110\parallel12\job12"
LMP = r"C:\Users\32805\AppData\Local\LAMMPS 30Sep2026-MSMPI\bin\lmp.exe"
MPI = r"D:\Program Files\MPI\Bin\mpiexec.exe"
NPROC = "1"
CORE_X, CORE_Y = 175.578489, 175.673363

# 三个固定参考能量（Fe_base / Fe_base_H / 本目录 log_baseline.lammps）
EBULK = -8025.96461068633
E_BULK_H = -8028.04249061087
EDIS = -169662.103503057

FIELDS = ["kind", "idx", "x", "y", "z", "r_core", "nn_dist", "E_dis_H", "Eb", "status",
          "x_H", "y_H", "z_H", "r_final"]


def parse_energy(text):
    """从 LAMMPS 输出里读 minimize 的最终能量（Energy initial, next-to-last, final 的第三个数）"""
    blocks = re.findall(r"Energy initial, next-to-last, final\s*=\s*\n\s*(\S+)\s+(\S+)\s+(\S+)", text)
    return float(blocks[-1][2]) if blocks else None


def parse_h(path):
    """从 relaxed0.lmp 里读 H（type 2）的弛豫后坐标，返回 (x, y, z) 或 None"""
    try:
        lines = open(path, encoding="ascii", errors="ignore").read().splitlines()
    except OSError:
        return None
    xlo, xhi = map(float, lines[5].split())
    ylo, yhi = map(float, lines[6].split())
    zlo, zhi = map(float, lines[7].split())
    labels = lines[8].split()[2:]
    col = {name: i for i, name in enumerate(labels)}
    n = int(lines[3])
    for l in lines[9:9 + n]:
        t = l.split()
        if int(t[col["type"]]) == 2:
            return (xlo + float(t[col["xs"]]) * (xhi - xlo),
                    ylo + float(t[col["ys"]]) * (yhi - ylo),
                    zlo + float(t[col["zs"]]) * (zhi - zlo))
    return None


def main(limit=None):
    out = os.path.join(WORK, "results.csv")
    done = set()
    if os.path.exists(out):
        for r in csv.DictReader(open(out, encoding="utf-8-sig")):
            done.add((r["kind"], r["idx"]))

    template = open(os.path.join(WORK, "minimize_template.in"), encoding="utf-8-sig").read()
    sites = [s for s in csv.DictReader(open(os.path.join(WORK, "sites.csv"), encoding="utf-8-sig"))
             if (s["kind"], s["idx"]) not in done]

    print(f"待算 {len(sites)} 个位点（已完成 {len(done)}）", flush=True)
    new = not os.path.exists(out)
    t0 = time.time()
    n = 0
    with open(out, "a", newline="", encoding="utf-8-sig") as fout:
        w = csv.DictWriter(fout, fieldnames=FIELDS)
        if new:
            w.writeheader()

        for s in sites:
            if limit is not None and n >= limit:
                break
            n += 1

            # ① Python：只把这一行的坐标填进 minimize.in
            body = (template.replace("__X__", s["x"])
                            .replace("__Y__", s["y"])
                            .replace("__Z__", s["z"]))
            open(os.path.join(WORK, "minimize.in"), "w", encoding="utf-8").write(body)

            # ② LAMMPS：和 simple 一样跑 main.in；不写日志文件（-log none）
            try:
                p = subprocess.run([MPI, "-n", NPROC, LMP, "-in", "main.in", "-log", "none"],
                                   cwd=WORK, capture_output=True, text=True,
                                   errors="ignore", timeout=300)
                text = p.stdout
            except subprocess.TimeoutExpired as e:
                text = (e.stdout or "") if isinstance(e.stdout, str) else ""

            # ③ Python：读能量、读 H 终态坐标、算 Eb 和 r_final
            e = parse_energy(text)
            h = parse_h(os.path.join(WORK, "relaxed0.lmp"))
            if e is None:
                eb, status = float("nan"), "fail"
            else:
                eb, status = (E_BULK_H - EBULK) - (e - EDIS), "ok"
            if h is None:
                hx = hy = hz = rf = ""
            else:
                hx, hy, hz = h
                rf = round(((hx - CORE_X) ** 2 + (hy - CORE_Y) ** 2) ** 0.5, 4)
                hx, hy, hz = round(hx, 4), round(hy, 4), round(hz, 4)
            w.writerow(dict(kind=s["kind"], idx=s["idx"], x=s["x"], y=s["y"], z=s["z"],
                            r_core=s["r_core_A"], nn_dist=s["nearest_Fe_A"],
                            E_dis_H=e if e is not None else "", Eb=eb, status=status,
                            x_H=hx, y_H=hy, z_H=hz, r_final=rf))
            fout.flush()

            if n % 10 == 0:
                print(f"{n}/{len(sites)}  {(time.time()-t0)/n:.1f} s/点", flush=True)

    print("done", flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else None)
