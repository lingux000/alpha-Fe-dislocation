"""
prepare_parallel.py —— 把 sites.csv 分成多个单核任务，生成并行作业目录和启动脚本

用法（在工作目录下）：
    python prepare_parallel.py                  # 用 config.py 里的默认参数
    python prepare_parallel.py --only-new       # 只分还没算的（results.csv 里 status=ok 的跳过）
    python prepare_parallel.py --dry-run        # 只打印分配结果，不写文件
    python prepare_parallel.py --name jobs --jobs 12 --p-jobs 4 --weight-p 5 --weight-e 2

做了什么：
    1) 读 sites.csv，按权重轮转分给各任务（P 核任务权重大 = 分得多，E 核任务分得少，
       这样快慢核的任务在同一时间结束）；
    2) 建 <name>/job1..jobN：复制输入文件（含 config.py），写各自的 sites.csv 和 run_batch.py
       （WORK 指向自己、NPROC=1）；
    3) 生成 start_<name>.bat：用 Windows 的 start /affinity 把每个任务绑到指定 CPU。

CPU 绑定假设（大小核 CPU，P 核的逻辑线程编号在前、E 核在后）：
    默认取 config.py 里的 P_CPUS / E_CPUS（P 核用每个物理核的一个线程，E 核逐个绑定）。
"""
import argparse
import csv
import glob
import io
import os
import shutil

import config as cfg

BASE = str(cfg.BASE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=BASE, help="工作目录")
    ap.add_argument("--name", default=cfg.JOB_DIR, help="任务目录名")
    ap.add_argument("--sites", default="sites.csv")
    ap.add_argument("--results", default="results.csv", help="--only-new 时用来判断已完成")
    ap.add_argument("--jobs", type=int, default=cfg.JOBS)
    ap.add_argument("--p-jobs", type=int, default=cfg.P_JOBS, help="前几个是 P 核任务")
    ap.add_argument("--weight-p", type=int, default=cfg.WEIGHT_P)
    ap.add_argument("--weight-e", type=int, default=cfg.WEIGHT_E)
    ap.add_argument("--p-cpus", default=",".join(map(str, cfg.P_CPUS)))
    ap.add_argument("--e-cpus", default=",".join(map(str, cfg.E_CPUS)))
    ap.add_argument("--run-batch", default="run_batch.py")
    ap.add_argument("--only-new", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    base = os.path.abspath(args.base)
    sites = list(csv.DictReader(open(os.path.join(base, args.sites), encoding="utf-8-sig")))
    done = set()
    if args.only_new:
        rp = os.path.join(base, args.results)
        if os.path.exists(rp):
            done = {(r["kind"], r["idx"]) for r in csv.DictReader(open(rp, encoding="utf-8-sig"))
                    if r.get("status") == "ok"}
    todo = [s for s in sites if (s["kind"], s["idx"]) not in done]
    print(f"sites {len(sites)}，已完成 {len(done)}，待分配 {len(todo)}")

    # 权重序列，按轮转分配（T/O、半径在各任务间大致均匀）
    weights = {}
    order = []
    for i in range(1, args.jobs + 1):
        w = args.weight_p if i <= args.p_jobs else args.weight_e
        weights[i] = w
        order += [i] * w
    buckets = {i: [] for i in range(1, args.jobs + 1)}
    for k, s in enumerate(todo):
        buckets[order[k % len(order)]].append(s)

    p_cpus = [int(x) for x in args.p_cpus.split(",") if x.strip() != ""]
    e_cpus = [int(x) for x in args.e_cpus.split(",") if x.strip() != ""]
    masks = {}
    for i in range(1, args.jobs + 1):
        cpus = p_cpus if i <= args.p_jobs else e_cpus
        idx = (i - 1) if i <= args.p_jobs else (i - 1 - args.p_jobs)
        if idx >= len(cpus):
            raise SystemExit(f"CPU 数量不够：job{i} 没有分配绑定核")
        masks[i] = 1 << cpus[idx]

    for i in range(1, args.jobs + 1):
        n = len(buckets[i])
        print(f"  job{i}: {n} 个位点, 权重 {weights[i]}, CPU {masks[i].bit_length()-1}, affinity=0x{masks[i]:X}")
    if args.dry_run:
        print("(dry-run，未写文件)")
        return

    outdir = os.path.join(base, args.name)
    if os.path.exists(outdir):
        shutil.rmtree(outdir)
    hdr = list(sites[0].keys())
    src_rb = io.open(os.path.join(base, args.run_batch), encoding="utf-8").read()
    inputs = (glob.glob(os.path.join(base, "init.in")) +
              glob.glob(os.path.join(base, "build.in")) +
              glob.glob(os.path.join(base, "main.in")) +
              glob.glob(os.path.join(base, "minimize_template.in")) +
              glob.glob(os.path.join(base, "*.fs")) +
              glob.glob(os.path.join(base, "Cij*.txt")) +
              glob.glob(os.path.join(base, "config.py")))
    for i in range(1, args.jobs + 1):
        d = os.path.join(outdir, f"job{i}")
        os.makedirs(d)
        for f in inputs:
            shutil.copyfile(f, os.path.join(d, os.path.basename(f)))
        with open(os.path.join(d, "sites.csv"), "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.DictWriter(fh, fieldnames=hdr)
            w.writeheader()
            w.writerows(buckets[i])
        # 每个任务目录里有一份 config.py（BASE 会自动解析到该任务目录），只需把 NPROC 改成 1
        rb = src_rb.replace('NPROC = str(cfg.NPROC)', 'NPROC = "1"')
        io.open(os.path.join(d, "run_batch.py"), "w", encoding="utf-8", newline="").write(rb)

    bat = os.path.join(base, f"start_{args.name}.bat")
    lines = ["@echo off", 'cd /d "%~dp0"',
             f"echo Starting {args.jobs} jobs, each pinned to one CPU ..."]
    for i in range(1, args.jobs + 1):
        tag = ("P" if i <= args.p_jobs else "E") + str(i if i <= args.p_jobs else i - args.p_jobs)
        lines.append(f'start "{tag}" /affinity {masks[i]:X} /D "%~dp0{args.name}\\job{i}" cmd /k python run_batch.py')
    lines.append("echo.")
    lines.append(f'echo {args.jobs} windows started. Wait for "done", then run merge.bat.')
    lines.append("pause")
    open(bat, "w", newline="\r\n", encoding="ascii").write("\n".join(lines) + "\n")
    print(f"写出 {outdir}（{args.jobs} 个任务）和 {bat}")


if __name__ == "__main__":
    main()
