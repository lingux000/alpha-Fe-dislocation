"""
split_sites.py —— 把 withH/<id>/sites.csv 分成 chunk，并生成 hpc/tasklist.csv。

只在本地运行（stdlib 即可）。
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

ROOT_DEFAULT = Path(__file__).resolve().parents[2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT_DEFAULT))
    ap.add_argument("--chunk-size", type=int, default=20)
    ap.add_argument("--angles", default=None, help="comma-separated ids, default all with sites.csv")
    ap.add_argument("--limit-per-angle", type=int, default=None,
                    help="only use the first N sites of each angle (for smoke tests)")
    args = ap.parse_args()

    root = Path(args.root).resolve()
    hpc = root / "hpc"
    hpc.mkdir(exist_ok=True)
    angles = [r["id"].strip() for r in csv.DictReader(open(root / "angles.csv", encoding="utf-8-sig"))]
    if args.angles:
        wanted = {x.strip() for x in args.angles.split(",")}
        angles = [a for a in angles if a in wanted]

    tasks = []
    for aid in angles:
        sites_path = root / "withH" / aid / "sites.csv"
        if not sites_path.exists():
            print(f"{aid}: sites.csv missing, skip")
            continue
        rows = list(csv.DictReader(open(sites_path, encoding="utf-8-sig")))
        if args.limit_per_angle:
            rows = rows[:args.limit_per_angle]
        if not rows:
            print(f"{aid}: no sites, skip")
            continue
        cdir = root / "withH" / aid / "chunks"
        rdir = root / "withH" / aid / "results"
        cdir.mkdir(parents=True, exist_ok=True)
        rdir.mkdir(parents=True, exist_ok=True)
        for old in cdir.glob("chunk_*.csv"):
            old.unlink()
        nchunk = math.ceil(len(rows) / args.chunk_size)
        for k in range(nchunk):
            chunk = rows[k * args.chunk_size:(k + 1) * args.chunk_size]
            cname = f"chunk_{k:03d}.csv"
            rname = f"chunk_{k:03d}.csv"
            cpath = cdir / cname
            with open(cpath, "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
                w.writeheader()
                w.writerows(chunk)
            tasks.append({
                "task_id": len(tasks),
                "angle": aid,
                "n_sites": len(chunk),
                "chunk_file": cpath.relative_to(root).as_posix(),
                "result_file": (rdir / rname).relative_to(root).as_posix(),
            })
        print(f"{aid}: {len(rows)} sites -> {nchunk} chunks (chunk_size={args.chunk_size})")

    if not tasks:
        print("no tasks generated")
        return

    with open(hpc / "tasklist.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["task_id", "angle", "n_sites", "chunk_file", "result_file"],
                           lineterminator="\n")
        w.writeheader()
        w.writerows(tasks)

    submit = hpc / "submit_h.sh"
    submit.write_text(
        "#!/bin/bash\n"
        "set -e\n"
        "cd \"$(dirname \"$0\")\"\n"
        "N=$(($(wc -l < tasklist.csv)-1))\n"
        "if [ \"$N\" -le 0 ]; then echo 'No H tasks'; exit 0; fi\n"
        "sbatch --array=0-$((N-1)) h_sites.slurm\n",
        encoding="ascii", newline="\n",
    )
    print(f"wrote {hpc / 'tasklist.csv'} with {len(tasks)} tasks")
    print(f"wrote {submit}")


if __name__ == "__main__":
    main()
