"""
make_models.py —— 在本地运行 Atomsk（通过 LAMMPS 的 shell 命令）生成 model.lmp。

用法：
    python make_models.py            # 跳过已存在的 model.lmp
    python make_models.py --force    # 重新生成
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2] #读取到mixed_dis目录
DEFAULT_LMP = r"C:\Users\32805\AppData\Local\LAMMPS 30Sep2026-MSMPI\bin\lmp.exe"


def read_model_header(path):
    lines = path.read_text(encoding="ascii", errors="ignore").splitlines()
    natoms = int(lines[2].split()[0])
    box = {}
    for line in lines:
        s = line.strip()
        if s.endswith("xlo xhi"):
            box["x"] = tuple(map(float, s.split()[:2]))
        elif s.endswith("ylo yhi"):
            box["y"] = tuple(map(float, s.split()[:2]))
        elif s.endswith("zlo zhi"):
            box["z"] = tuple(map(float, s.split()[:2]))
        elif s.startswith("Atoms"):
            break
    return natoms, box


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    lmp = os.environ.get("LMP_EXE", DEFAULT_LMP)
    angles = list(csv.DictReader(open(ROOT / "angles.csv", encoding="utf-8-sig")))
    for row in angles:
        cid = row["id"].strip()
        bdir = ROOT / "baseline" / cid
        model = bdir / "model.lmp"
        if model.exists() and not args.force:
            print(f"{cid}: model.lmp exists, skip")
            continue
        log = bdir / "make_model.log"
        print(f"{cid}: generating model ...", flush=True)
        p = subprocess.run(
            [lmp, "-in", "make_model.in", "-log", log.name],
            cwd=bdir, capture_output=True, text=True, errors="ignore",
        )
        if p.returncode != 0 or not model.exists():
            sys.stderr.write(p.stdout[-3000:])
            sys.stderr.write(p.stderr[-3000:])
            raise SystemExit(f"model generation failed for {cid}")
        meta = json.loads((bdir / "case.json").read_text(encoding="utf-8"))
        natoms, box = read_model_header(model)
        dx = max(abs(box["x"][0] - 0.0), abs(box["x"][1] - meta["xbox"]))
        dy = max(abs(box["y"][0] - 0.0), abs(box["y"][1] - meta["ybox"]))
        dz = max(abs(box["z"][0] - 0.0), abs(box["z"][1] - meta["zbox"]))
        if max(dx, dy, dz) > 0.05:
            raise SystemExit(f"{cid}: Atomsk box mismatch dx={dx} dy={dy} dz={dz}")
        if "ERROR" in p.stdout:
            raise SystemExit(f"{cid}: ERROR in LAMMPS/Atomsk output")
        print(f"{cid}: atoms={natoms}, box=({box['x']},{box['y']},{box['z']})", flush=True)

    print("done")


if __name__ == "__main__":
    main()
