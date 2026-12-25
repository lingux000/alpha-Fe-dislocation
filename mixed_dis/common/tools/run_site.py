"""
run_site.py —— 本地小样本测试用的单个 H 位点（或一个 chunk）单核 LAMMPS 计算。

注意：超算批量 H 阶段不使用此脚本（集群不需要 Python），改用 hpc/run_chunk.sh。

设计：
  - 读取 baseline 的 relaxed0_ref.data（与 find_sites 使用的文件相同）
  - 在临时目录中插一个 H，运行 main_H.in
  - 解析 E.txt 中的 E_DIS_H
  - 从 relaxed0_H.dump 读取弛豫后的 H 最终坐标 x_H,y_H,z_H
  - 不调用 Atomsk，不生成/读取 Cij，不复用 build.in

用法（单个位点）：
    python run_site.py --root <mixed_dis> --angle u1_v0 --kind T --idx 0

用法（Slurm 数组 chunk）：
    python run_site.py --root <mixed_dis> --task-index <SLURM_ARRAY_TASK_ID>

集群环境由 hpc/env.sh 设置 LMP_CMD，例如：
    export LMP_CMD="mpirun -np 1 lmp_mpi"
"""

import argparse
import csv
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT_DEFAULT = Path(__file__).resolve().parents[2]
TEMPLATES = ROOT_DEFAULT / "common" / "templates"


def link_or_copy(src: Path, dst: Path):
    if dst.exists() or dst.is_symlink():
        try:
            dst.unlink()
        except OSError:
            pass
    try:
        os.symlink(src, dst)
    except (OSError, NotImplementedError):
        shutil.copyfile(src, dst)


def get_lmp_cmd(args):
    if args.lmp_cmd:
        return shlex.split(args.lmp_cmd)
    env_cmd = os.environ.get("LMP_CMD")
    if env_cmd:
        return shlex.split(env_cmd)
    if args.lmp_exe:
        return [args.lmp_exe]
    if os.name == "nt":
        return [r"C:\Users\32805\AppData\Local\LAMMPS 30Sep2026-MSMPI\bin\lmp.exe"]
    return ["lmp_mpi"]


RESULT_FIELDS = ["angle", "kind", "idx", "x", "y", "z", "E_dis_H", "status",
                 "x_H", "y_H", "z_H"]


def parse_energy(path):
    text = Path(path).read_text(encoding="utf-8", errors="ignore")
    m = re.search(r"E_DIS_H\s+(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)", text)
    return float(m.group(1)) if m else None


def parse_h_dump(path):
    """Read the single relaxed H atom (type 2) from relaxed0_H.dump."""
    lines = Path(path).read_text(encoding="ascii", errors="ignore").splitlines()
    labels = None
    col = {}
    for line in lines:
        if line.startswith("ITEM: ATOMS"):
            labels = line.split()[2:]
            col = {name: i for i, name in enumerate(labels)}
            continue
        if labels is None:
            continue
        parts = line.split()
        if len(parts) < len(labels):
            continue
        if int(parts[col["type"]]) != 2:
            continue
        if {"xu", "yu", "zu"} <= set(col):
            return (float(parts[col["xu"]]), float(parts[col["yu"]]),
                    float(parts[col["zu"]]))
        return (float(parts[col["x"]]), float(parts[col["y"]]),
                float(parts[col["z"]]))
    return None


def prepare_site(angle, kind, idx, x, y, z, meta, site_row, templates, root, scratch, keep):
    # H input files use the same relaxed reference and potential
    for name in ("init_H.in", "load_relaxed.in", "main_H.in"):
        shutil.copyfile(templates / name, scratch / name)
    link_or_copy(templates.parent / "potential" / "PotentialB_Mod3_H3.fs",
                 scratch / "PotentialB_Mod3_H3.fs")
    link_or_copy(root / "baseline" / angle / "relaxed0_ref.data",
                 scratch / "relaxed0_ref.data")
    tpl = (templates / "minimize_H.in.tpl").read_text(encoding="utf-8")
    tpl = tpl.replace("__X__", f"{x:.10f}").replace("__Y__", f"{y:.10f}").replace("__Z__", f"{z:.10f}")
    (scratch / "minimize_H.in").write_text(tpl, encoding="ascii")


def run_one(root, angle, site_row, meta, templates, lmp_cmd, keep=False,
            scratch_root=None, timeout=1800):
    kind = site_row["kind"]
    idx = site_row["idx"]
    x, y, z = (float(site_row[k]) for k in ("x", "y", "z"))
    bdir = root / "baseline" / angle
    if scratch_root is None:
        scratch_root = root / "withH" / angle / "scratch"
    scratch_root.mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(prefix=f"{kind}{idx}_", dir=scratch_root))
    prepare_site(angle, kind, idx, x, y, z, meta, site_row, templates, root, scratch, keep)
    t0 = time.time()
    status = "ok"
    energy = None
    h = None
    note = ""
    try:
        p = subprocess.run(
            lmp_cmd + ["-in", "main_H.in", "-log", "none"],
            cwd=scratch, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True, errors="ignore", timeout=timeout,
        )
        out = (p.stdout or "") + "\n" + (p.stderr or "")
        (scratch / "lammps.out").write_text(out, encoding="utf-8", errors="ignore")
        if p.returncode != 0:
            status = "fail"
            note = f"returncode={p.returncode}"
        elif "ERROR" in out:
            status = "fail"
            note = "ERROR in output"
        else:
            efile = scratch / "E.txt"
            energy = parse_energy(efile) if efile.exists() else None
            hfile = scratch / "relaxed0_H.dump"
            h = parse_h_dump(hfile) if hfile.exists() else None
            if energy is None:
                status = "fail"
                note = "missing E.txt energy"
            elif h is None:
                status = "fail"
                note = "missing relaxed H coordinates"
    except subprocess.TimeoutExpired:
        status = "fail"
        note = "timeout"
    except Exception as exc:
        status = "fail"
        note = repr(exc)
    dt = time.time() - t0
    if status == "ok" and not keep:
        shutil.rmtree(scratch, ignore_errors=True)
    return {
        "angle": angle, "kind": kind, "idx": idx,
        "x": x, "y": y, "z": z,
        "E_dis_H": energy if energy is not None else "",
        "status": status,
        "x_H": h[0] if h else "",
        "y_H": h[1] if h else "",
        "z_H": h[2] if h else "",
        "wall_s": round(dt, 2), "note": note,
    }


def read_sites(sites_path):
    with open(sites_path, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT_DEFAULT))
    ap.add_argument("--angle")
    ap.add_argument("--kind")
    ap.add_argument("--idx")
    ap.add_argument("--task-index", type=int, help="Slurm array index into hpc/tasklist.csv")
    ap.add_argument("--lmp-exe", default=None)
    ap.add_argument("--lmp-cmd", default=None)
    ap.add_argument("--keep-scratch", action="store_true")
    ap.add_argument("--timeout", type=int, default=1800)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    root = Path(args.root).resolve()
    templates = root / "common" / "templates"
    lmp_cmd = get_lmp_cmd(args)

    if args.task_index is not None:
        tasklist = root / "hpc" / "tasklist.csv"
        with open(tasklist, newline="", encoding="utf-8-sig") as f:
            tasks = list(csv.DictReader(f))
        task = tasks[args.task_index]
        angle = task["angle"]
        chunk = root / task["chunk_file"]
        result_path = root / task["result_file"]
        meta = json.loads((root / "baseline" / angle / "case.json").read_text(encoding="utf-8"))
        sites = list(csv.DictReader(open(chunk, newline="", encoding="utf-8-sig")))
        result_path.parent.mkdir(parents=True, exist_ok=True)
        expected_header = ",".join(RESULT_FIELDS)
        if result_path.exists() and result_path.stat().st_size > 0:
            with open(result_path, newline="", encoding="utf-8-sig") as f:
                first = f.readline().rstrip("\r\n")
            if first != expected_header:
                raise SystemExit(
                    f"{result_path} uses an old or non-final-coordinate schema; "
                    "archive/move it before rerunning."
                )
        done = set()
        if result_path.exists() and result_path.stat().st_size > 0:
            with open(result_path, newline="", encoding="utf-8-sig") as f:
                for r in csv.DictReader(f):
                    if r.get("status") == "ok" and r.get("x_H", "").strip():
                        done.add((r["kind"], r["idx"]))
        new = not result_path.exists() or result_path.stat().st_size == 0
        with open(result_path, "a", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=RESULT_FIELDS, lineterminator="\n")
            if new:
                w.writeheader()
            for s in sites:
                if (s["kind"], s["idx"]) in done:
                    continue
                print(f"{angle} {s['kind']}{s['idx']} ...", flush=True)
                res = run_one(root, angle, s, meta, templates, lmp_cmd,
                              keep=args.keep_scratch, timeout=args.timeout)
                w.writerow({k: res.get(k, "") for k in RESULT_FIELDS})
                f.flush()
        print(f"chunk {args.task_index} done")
        return

    if not (args.angle and args.kind and args.idx):
        raise SystemExit("need --angle --kind --idx or --task-index")
    meta = json.loads((root / "baseline" / args.angle / "case.json").read_text(encoding="utf-8"))
    sites = read_sites(root / "withH" / args.angle / "sites.csv")
    site = next(s for s in sites if s["kind"] == args.kind and s["idx"] == args.idx)
    res = run_one(root, args.angle, site, meta, templates, lmp_cmd,
                  keep=args.keep_scratch, timeout=args.timeout)
    print(res)
    if args.out:
        out = Path(args.out)
        with open(out, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=RESULT_FIELDS, lineterminator="\n")
            w.writeheader()
            w.writerow({k: res.get(k, "") for k in RESULT_FIELDS})


if __name__ == "__main__":
    main()
