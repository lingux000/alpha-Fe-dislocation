#!/bin/bash
#SBATCH --job-name=h_lattice
#SBATCH -p batch
#SBATCH -q batch
#SBATCH --no-requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH -o logs/%x_%A.out
#SBATCH -e logs/%x_%A.err

set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
ROOT="$(cd .. && pwd)"
MIXED_ROOT="${MIXED_DIS_ROOT:-$(cd "$ROOT/.." && pwd)/mixed_dis}"
POT="$MIXED_ROOT/common/potential/PotentialB_Mod3_H3.fs"
if [ ! -f "$POT" ]; then
  echo "missing potential: $POT (set MIXED_DIS_ROOT)" >&2
  exit 2
fi

source "$ROOT/hpc/env.sh"
set -u

LATTICE="$ROOT/lattice"
mkdir -p "$LATTICE/runs"
for T in 400 500 600; do
  RUNDIR="$LATTICE/runs/T${T}"
  mkdir -p "$RUNDIR"
  cd "$RUNDIR"
  echo "lattice calibration: T=${T} K -> $RUNDIR"
  ${LMP_CMD} -in "$LATTICE/in.lattice" -log log.lammps \
    -var TEMP "$T" -var POT_FILE "$POT" \
    -var EQUIL_STEPS "${EQUIL_STEPS:-50000}" \
    -var PROD_STEPS "${PROD_STEPS:-100000}"
done

cd "$LATTICE"
if command -v python3 >/dev/null 2>&1; then
  PYTHON=python3
elif command -v python >/dev/null 2>&1; then
  PYTHON=python
else
  echo "a(T) time series written under $LATTICE/runs; run summarize_lattice.py locally" >&2
  exit 0
fi
"$PYTHON" summarize_lattice.py --runs-dir "$LATTICE/runs" --out "$LATTICE/a_T.csv" \
  --temperatures 400,500,600
