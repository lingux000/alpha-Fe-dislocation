#!/bin/bash
#SBATCH --job-name=screw_center_base
#SBATCH -p batch
#SBATCH -q batch
#SBATCH --no-requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH --array=0-0
#SBATCH -o logs/%x_%A_%a.out
#SBATCH -e logs/%x_%A_%a.err

set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
ROOT="$(cd .. && pwd)"
ID=$(tail -n +2 "$ROOT/angles.csv" | tr -d '\r' | sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" | cut -d, -f1)
if [ -z "$ID" ]; then
  echo "no angle id for array index $SLURM_ARRAY_TASK_ID" >&2
  exit 2
fi
cd "$ROOT/baseline/$ID"
source "$ROOT/hpc/env.sh"
set -u

mpirun -np 1 lmp_mpi -in main_noH.in -log log.lammps
