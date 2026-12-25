#!/bin/bash
# 纯 bash/awk/sed 的单核 H chunk 执行脚本；不依赖 Python。
# 用法（在 hpc/ 目录或从 h_sites.slurm 调用）：
#   bash run_chunk.sh <angle> <chunk_file> <result_file>
#
# 结果表头：
#   angle,kind,idx,x,y,z,E_dis_H,status,x_H,y_H,z_H
# 其中 x,y,z 是插氢前的候选位点，x_H,y_H,z_H 是弛豫后的 H 最终坐标。
# 画图、汇总只能使用 x_H,y_H,z_H；不要再从 sites.csv 回查插氢坐标。

set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ANGLE="${1:-}"
CHUNK_REL="${2:-}"
RESULT_REL="${3:-}"
CHUNK="$ROOT/$CHUNK_REL"
RESULT="$ROOT/$RESULT_REL"
TEMPLATES="$ROOT/common/templates"
POT="$ROOT/common/potential/PotentialB_Mod3_H3.fs"
RELAX="$ROOT/baseline/$ANGLE/relaxed0_ref.data"
SCRATCH_PARENT="$ROOT/withH/$ANGLE/scratch"
SCRATCH_ROOT="$SCRATCH_PARENT/task_${SLURM_ARRAY_TASK_ID:-local}_$$"
KEEP_SCRATCH="${KEEP_SCRATCH:-0}"
HEADER="angle,kind,idx,x,y,z,E_dis_H,status,x_H,y_H,z_H"

if [ -z "$ANGLE" ] || [ -z "$CHUNK_REL" ] || [ -z "$RESULT_REL" ]; then
  echo "usage: bash run_chunk.sh <angle> <chunk_file> <result_file>" >&2
  exit 2
fi
if [ ! -f "$CHUNK" ]; then echo "missing chunk: $CHUNK" >&2; exit 2; fi
if [ ! -f "$RELAX" ]; then echo "missing relaxed reference: $RELAX" >&2; exit 2; fi

is_number() {
  awk -v v="$1" 'BEGIN{
    if (v ~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/) exit 0;
    exit 1
  }'
}

mkdir -p "$(dirname "$RESULT")" "$SCRATCH_ROOT"
if [ -s "$RESULT" ]; then
  IFS= read -r existing_header < "$RESULT"
  if [ "$existing_header" != "$HEADER" ]; then
    echo "ERROR: $RESULT uses an old or non-final-coordinate schema." >&2
    echo "Archive/move the existing result files, then submit this chunk again." >&2
    echo "Expected header: $HEADER" >&2
    exit 3
  fi
else
  printf '%s\n' "$HEADER" > "$RESULT"
fi

tail -n +2 "$CHUNK" | tr -d '\r' | while IFS=, read -r kind idx x y z r d; do
  [ -z "${kind:-}" ] && continue

  # Skip only rows that succeeded and have the relaxed H coordinates.
  if awk -F, -v k="$kind" -v i="$idx" \
      'NR>1 && $2==k && $3==i && $8=="ok" && $9!=""{f=1} END{exit !f}' \
      "$RESULT"; then
    continue
  fi

  scratch=$(mktemp -d "$SCRATCH_ROOT/${kind}${idx}.XXXXXX")
  cp "$TEMPLATES/init_H.in" "$scratch/init_H.in"
  cp "$TEMPLATES/load_relaxed.in" "$scratch/load_relaxed.in"
  cp "$TEMPLATES/main_H.in" "$scratch/main_H.in"
  ln -sf "$POT" "$scratch/PotentialB_Mod3_H3.fs"
  ln -sf "$RELAX" "$scratch/relaxed0_ref.data"
  sed -e "s/__X__/${x}/g" -e "s/__Y__/${y}/g" -e "s/__Z__/${z}/g" \
    "$TEMPLATES/minimize_H.in.tpl" > "$scratch/minimize_H.in"

  start=$(date +%s)
  # Redirect stdin so LAMMPS/MPI cannot consume the remaining lines of the chunk CSV.
  ( cd "$scratch" && ${LMP_CMD:-lmp_mpi} -in main_H.in -log none < /dev/null > lammps.out 2>&1 )
  rc=$?
  end=$(date +%s)
  wall=$((end - start))

  E=""
  if [ "$rc" -eq 0 ] && [ -f "$scratch/E.txt" ]; then
    E=$(awk '/E_DIS_H/{print $2; exit}' "$scratch/E.txt")
  fi

  # Read the relaxed H atom from the final dump.  The template writes only the
  # H group and uses the fixed columns id type xu yu zu.
  HX=""; HY=""; HZ=""
  H_DUMP="$scratch/relaxed0_H.dump"
  if [ "$rc" -eq 0 ] && [ -f "$H_DUMP" ]; then
    HXYZ=$(awk '/^ITEM: ATOMS/{getline; print $3, $4, $5; exit}' "$H_DUMP")
    if [ -n "$HXYZ" ]; then
      set -- $HXYZ
      HX="${1:-}"; HY="${2:-}"; HZ="${3:-}"
    fi
  fi

  if [ "$rc" -ne 0 ]; then
    status=fail; note="rc=$rc"
  elif ! grep -q "ERROR" "$scratch/lammps.out"; then
    if [ -z "$E" ]; then
      status=fail; note="missing_E"
    elif ! is_number "$E"; then
      status=fail; note="bad_E"
    elif [ -z "$HX" ] || [ -z "$HY" ] || [ -z "$HZ" ]; then
      status=fail; note="missing_H"
    elif ! is_number "$HX" || ! is_number "$HY" || ! is_number "$HZ"; then
      status=fail; note="bad_H"
    else
      status=ok; note=""
    fi
  else
    status=fail; note="lammps_error"
  fi

  printf '%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n' \
    "$ANGLE" "$kind" "$idx" "$x" "$y" "$z" "$E" "$status" "$HX" "$HY" "$HZ" >> "$RESULT"

  if [ "$status" = "ok" ] && [ "$KEEP_SCRATCH" != "1" ]; then
    rm -rf "$scratch"
  fi
  echo "$ANGLE $kind$idx $status wall_s=$wall note=$note" >&2
done

# 所有成功位点的 scratch 已删除；若本任务目录为空则连同父 scratch 目录一起删掉。
# 其他并行任务仍有自己的 task_* 子目录时，rmdir 会失败但不会影响它们。
rmdir "$SCRATCH_ROOT" 2>/dev/null || true
rmdir "$SCRATCH_PARENT" 2>/dev/null || true
