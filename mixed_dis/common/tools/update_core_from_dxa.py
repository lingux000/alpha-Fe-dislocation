"""
update_core_from_dxa.py —— 从 OVITO DXA 导出的位错表读取位错线 XY，写入 case.json 的 xc/yc。

表格需包含 “Head vertex coordinates” 和 “Tail vertex coordinates” 两列；
支持逗号、制表符或连续空格分隔的导出文本。默认取 Length 最大的一行，
xc/yc 取该行 Head/Tail 顶点 XY 的平均值。
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path

ROOT_DEFAULT = Path(__file__).resolve().parents[2]
NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")


def split_row(line):
    if "\t" in line:
        return [c.strip() for c in line.strip().split("\t")]
    if "," in line:
        return [c.strip() for c in next(csv.reader([line]))]
    return [c.strip() for c in re.split(r"\s{2,}", line.strip())]


def numbers(text):
    return [float(x) for x in NUMBER.findall(text)]


def parse_table(path):
    lines = [l.rstrip("\n") for l in open(path, encoding="utf-8-sig", errors="ignore")
             if l.strip()]
    header_index = None
    for i, line in enumerate(lines):
        if "Head vertex" in line and "Tail vertex" in line:
            header_index = i
            break
    if header_index is None:
        raise SystemExit(f"cannot find DXA header (Head/Tail vertex) in {path}")

    header = split_row(lines[header_index])

    def find_col(name):
        for j, h in enumerate(header):
            if name.lower() in h.lower():
                return j
        return None

    c_head = find_col("Head vertex")
    c_tail = find_col("Tail vertex")
    c_len = find_col("Length")
    if c_head is None or c_tail is None:
        raise SystemExit(f"missing Head/Tail column in {path}: {header}")

    rows = []
    for line in lines[header_index + 1:]:
        parts = split_row(line)
        head = numbers(parts[c_head]) if len(parts) > c_head else []
        tail = numbers(parts[c_tail]) if len(parts) > c_tail else []
        if len(head) < 2 or len(tail) < 2:
            # 最后 6 个数字固定是 Head xyz + Tail xyz，兼容任意分隔符
            vals = numbers(line)
            if len(vals) < 6:
                continue
            head, tail = vals[-6:-3], vals[-3:]
        length = None
        if c_len is not None and len(parts) > c_len:
            vals = numbers(parts[c_len])
            if vals:
                length = vals[0]
        rows.append({"head": head[:3], "tail": tail[:3], "length": length})
    if not rows:
        raise SystemExit(f"no dislocation rows in {path}")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT_DEFAULT))
    ap.add_argument("--angle", required=True)
    ap.add_argument("--table", required=True, help="OVITO DXA exported table file")
    ap.add_argument("--row", type=int, default=None,
                    help="row index to use; default is the longest line")
    args = ap.parse_args()

    root = Path(args.root).resolve()
    rows = parse_table(args.table)
    if args.row is None:
        idx = max(range(len(rows)),
                  key=lambda i: rows[i]["length"] if rows[i]["length"] is not None else -1.0)
    else:
        idx = args.row
    seg = rows[idx]
    xc = round(0.5 * (seg["head"][0] + seg["tail"][0]), 4)
    yc = round(0.5 * (seg["head"][1] + seg["tail"][1]), 4)

    case_path = root / "baseline" / args.angle / "case.json"
    meta = json.loads(case_path.read_text(encoding="utf-8"))
    meta["xc"] = xc
    meta["yc"] = yc
    case_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(f"{args.angle}: xc={xc:.6f}  yc={yc:.6f}  (row {idx}, length={seg['length']})")
    print(f"wrote {case_path}")


if __name__ == "__main__":
    main()
