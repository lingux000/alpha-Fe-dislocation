r"""
merge_results.py —— 把主 results.csv和 parallel\job1..8\results.csv
合并成完整的 results.csv，并做完整性/坐标校验。

用法：
    python merge_results.py

行为：
    - 以 sites.csv 为准，逐行找对应结果；
    - 8 份任务结果中同一 (kind, idx) 的重复行只保留一条；
    - 合并前会把当前 results.csv 备份为 results_before_merge.csv；
    - 打印缺失点数、失败状态数。
r"""
import csv
import glob
import os
import shutil

import config as cfg

BASE = str(cfg.BASE)
MAIN = os.path.join(BASE, "results.csv")
FIELDS = ["kind", "idx", "x", "y", "z", "r_core", "nn_dist", "E_dis_H", "Eb", "status",
          "x_H", "y_H", "z_H", "r_final"]


def load(path):
    with open(path, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def main():
    sites = load(os.path.join(BASE, "sites.csv"))
    rows = []
    if os.path.exists(MAIN):
        rows += load(MAIN)
    job_files = []
    for name in (cfg.JOB_DIR, "parallel"):
        job_files += sorted(glob.glob(os.path.join(BASE, name, "job*", "results.csv")))
    for p in job_files:
        rows += load(p)
    print(f"读取：主结果 {len(load(MAIN)) if os.path.exists(MAIN) else 0} 行，"
          f"任务结果 {len(job_files)} 个文件、{len(rows) - (len(load(MAIN)) if os.path.exists(MAIN) else 0)} 行")

    merged = {}
    for r in rows:
        k = (r["kind"], r["idx"])
        if k in merged:
            # 重复时保留 status=ok 的那条
            if merged[k].get("status") != "ok" and r.get("status") == "ok":
                merged[k] = r
        else:
            merged[k] = r

    out = []
    missing = []
    mismatch = 0
    for s in sites:
        k = (s["kind"], s["idx"])
        if k not in merged:
            missing.append(k)
            continue
        r = merged[k]
        if (abs(float(r["x"]) - float(s["x"])) > 1e-4 or
                abs(float(r["y"]) - float(s["y"])) > 1e-4 or
                abs(float(r["z"]) - float(s["z"])) > 1e-4):
            mismatch += 1
        out.append({f: r.get(f, "") for f in FIELDS})

    if os.path.exists(MAIN):
        shutil.copyfile(MAIN, os.path.join(BASE, "results_before_merge.csv"))

    out.sort(key=lambda r: (0 if r["kind"] == "T" else 1, int(r["idx"])))
    with open(MAIN, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(out)

    fail = sum(1 for r in out if r.get("status") != "ok")
    print(f"合并完成：写入 results.csv {len(out)} 行（sites.csv 共 {len(sites)} 个）")
    print(f"  缺失 {len(missing)} 个" + (f"，前 5 个：{missing[:5]}" if missing else ""))
    print(f"  坐标不一致 {mismatch} 个，status 非 ok {fail} 个")
    if not missing and fail == 0:
        print(f"  全部 {len(sites)} 个位点已完成，可以直接画图。")
    else:
        print("  还有位点未算完，等所有任务窗口都显示 done 后再运行一次本脚本。")


if __name__ == "__main__":
    main()
