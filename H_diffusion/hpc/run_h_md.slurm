#!/bin/bash
#SBATCH --job-name=h_md
#SBATCH -p batch
#SBATCH -q batch
#SBATCH --no-requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --array=0-2
#SBATCH -o logs/%x_%A_%a.out
#SBATCH -e logs/%x_%A_%a.err

set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
ROOT="$(cd .. && pwd)"
MIXED_ROOT="${MIXED_DIS_ROOT:-$(cd "$ROOT/.." && pwd)/mixed_dis}"
source "$ROOT/hpc/env.sh"
set -u

LINE=$(tail -n +2 tasklist.csv | tr -d '\r' | sed -n "$((SLURM_ARRAY_TASK_ID + 1))p")
if [ -z "$LINE" ]; then
  echo "no MD task for array index $SLURM_ARRAY_TASK_ID" >&2
  exit 2
fi
IFS=, read -r TASK_ID ANGLE TEMP SEED SCALE XH YH ZH RUN_REL <<< "$LINE"

DATA="$MIXED_ROOT/baseline/$ANGLE/relaxed0_ref.data"
POT="$MIXED_ROOT/common/potential/PotentialB_Mod3_H3.fs"
if [ ! -f "$DATA" ]; then
  echo "missing baseline data: $DATA" >&2
  exit 2
fi
if [ ! -f "$POT" ]; then
  echo "missing potential: $POT" >&2
  exit 2
fi

RUNDIR="$ROOT/$RUN_REL"
mkdir -p "$RUNDIR"
cd "$RUNDIR"
echo "H MD task=${TASK_ID} angle=${ANGLE} T=${TEMP} K run_dir=${RUNDIR}"
${LMP_CMD} -in "$ROOT/common/run_H_md.in" -log log.lammps \
  -var TEMP "$TEMP" -var SCALE "$SCALE" -var SEED "$SEED" \
  -var X_H "$XH" -var Y_H "$YH" -var Z_H "$ZH" \
  -var DATA_FILE "$DATA" -var POT_FILE "$POT" \
  -var EQUIL_STEPS "${EQUIL_STEPS:-40000}" \
  -var PROD_STEPS "${PROD_STEPS:-400000}" \
  -var H_DUMP_EVERY "${H_DUMP_EVERY:-200}" \
  -var ALL_DUMP_EVERY "${ALL_DUMP_EVERY:-40000}"
