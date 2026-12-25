"""
collect_max.py —— 汇总每个角度的最大氢俘获能。

Eb = (EBULK_H - EBULK) - (E_DIS_H - EDIS)

H 的最终坐标只从 H 结果的 x_H,y_H,z_H 读取；r_final 在这里由最终坐标计算，
不再使用 sites.csv 中的插氢前坐标，也不把 r_final 写回 HPC 原始结果。

只在本地运行。
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from pathlib import Path

ROOT_DEFAULT = Path(__file__).resolve().parents[2]
RESULT_FIELDS = ["angle", "kind", "idx", "x", "y", "z", "E_dis_H", "status",
                 "x_H", "y_H", "z_H"]


def parse_edis(path):
    text = Path(path).read_text(encoding="utf-8", errors="ignore")
    m = re.search(r"EDIS\s+(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)", text)
    if m:
        return float(m.group(1))
    # fallback: LAMMPS log final energy
    m = re.search(r"Energy initial, next-to-last, final\s*=\s*\n\s*\S+\s+\S+\s+(\S+)", text)
    return float(m.group(1)) if m else None


def load_results(result_files):
    """Read, validate and deduplicate the per-chunk H results."""
    rows = []
    for rf in result_files:
        with open(rf, newline="", encoding="utf-8-sig") as f:
            reader = csv.DictReader(f)
            missing = [c for c in ("x_H", "y_H", "z_H") if c not in (reader.fieldnames or [])]
            if missing:
                raise SystemExit(
                    f"{rf} uses the old schema (missing {', '.join(missing)}). "
                    "Archive/move the pre-relaxation result files and rerun the H stage."
                )
            rows.extend(list(reader))

    # A failed row may be followed by a successful retry.  Keep the best row per site.
    best = {}
    for r in rows:
        key = (r.get("kind", ""), r.get("idx", ""))
        has_coords = all(str(r.get(c, "")).strip() for c in ("x_H", "y_H", "z_H"))
        score = (r.get("status") == "ok", has_coords)
        if key not in best or score > best[key][0]:
            best[key] = (score, r)
    return [r for _, r in best.values()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(ROOT_DEFAULT))
    args = ap.parse_args()
    root = Path(args.root).resolve()

    ref = json.loads((root / "reference" / "energies.json").read_text(encoding="utf-8"))
    ebulk = float(ref["EBULK"])
    ebulk_h = float(ref["EBULK_H"])
    print(f"references: EBULK={ebulk:.10f}  EBULK_H={ebulk_h:.10f}  status={ref.get('status')}")
    if ref.get("status") != "cluster_recomputed":
        print("WARNING: reference energies are not from the cluster LAMMPS yet.")

    angles = list(csv.DictReader(open(root / "angles.csv", encoding="utf-8-sig")))
    rows_out = []
    all_rows = []
    for a in angles:
        aid = a["id"].strip()
        bdir = root / "baseline" / aid
        hdir = root / "withH" / aid
        if not (bdir / "Edis.txt").exists():
            print(f"{aid}: no Edis.txt")
            continue
        edis = parse_edis(bdir / "Edis.txt")
        meta = json.loads((bdir / "case.json").read_text(encoding="utf-8"))
        core_x = float(meta["xc"]) if meta.get("xc") is not None else float(meta["xdis"])
        core_y = float(meta["yc"]) if meta.get("yc") is not None else float(meta["ydis"])
        result_files = sorted((hdir / "results").glob("chunk_*.csv"))
        site_rows = []
        if (hdir / "sites.csv").exists():
            site_rows = list(csv.DictReader(open(hdir / "sites.csv", encoding="utf-8-sig")))
        results = load_results(result_files)

        missing_coords = [
            r for r in results
            if r.get("status") == "ok"
            and not all(str(r.get(c, "")).strip() for c in ("x_H", "y_H", "z_H"))
        ]
        if missing_coords:
            raise SystemExit(
                f"{aid}: {len(missing_coords)} status=ok rows have no final H coordinates. "
                "Archive the pre-relaxation results and rerun the H stage."
            )

        vals = []
        for r in results:
            if r.get("status") != "ok":
                continue
            try:
                e_dis_h = float(r["E_dis_H"])
                x_h, y_h, z_h = (float(r[k]) for k in ("x_H", "y_H", "z_H"))
            except (ValueError, KeyError):
                continue
            if not all(math.isfinite(v) for v in (e_dis_h, x_h, y_h, z_h)):
                continue
            r_final = math.hypot(x_h - core_x, y_h - core_y)
            eb = (ebulk_h - ebulk) - (e_dis_h - edis)
            vals.append((eb, r_final, r))
            all_rows.append({
                **r,
                "r_final": r_final,
                "Eb": eb,
                "theta_deg": meta["theta_deg"],
            })

        n_sites = len(site_rows)
        n_done = len(vals)
        n_fail = sum(1 for r in results if r.get("status") != "ok")
        if vals:
            eb_max, r_max, rmax = max(vals, key=lambda t: t[0])
            rows_out.append({
                "angle": aid,
                "theta_deg": f"{meta['theta_deg']:.4f}",
                "u": meta["u"], "v": meta["v"],
                "Edis": f"{edis:.10f}",
                "n_sites": n_sites,
                "n_done": n_done,
                "n_fail": n_fail,
                "max_Eb_eV": f"{eb_max:.8f}",
                "max_kind": rmax["kind"],
                "max_idx": rmax["idx"],
                "max_x_H": rmax["x_H"],
                "max_y_H": rmax["y_H"],
                "max_z_H": rmax["z_H"],
                "max_r_final": f"{r_max:.4f}",
            })
            print(f"{aid}: n_sites={n_sites} done={n_done} fail={n_fail} "
                  f"max_Eb={eb_max:.6f} eV ({rmax['kind']}{rmax['idx']})")
        else:
            print(f"{aid}: no completed H results")

    outdir = root / "analysis" / "results"
    outdir.mkdir(exist_ok=True)
    if rows_out:
        with open(outdir / "summary_max.csv", "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
            w.writeheader()
            w.writerows(rows_out)
    if all_rows:
        fields = ["angle", "kind", "idx", "x", "y", "z", "E_dis_H", "status",
                  "x_H", "y_H", "z_H", "r_final", "Eb", "theta_deg"]
        with open(outdir / "all_results.csv", "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(all_rows)
    print(f"wrote {outdir / 'summary_max.csv'}")


if __name__ == "__main__":
    main()
