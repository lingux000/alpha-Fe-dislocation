#!/bin/bash
#SBATCH --job-name=mixed_ref
#SBATCH -p fast
#SBATCH -q fast
#SBATCH --no-requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
#SBATCH --array=0-1
#SBATCH -o logs/%x_%A_%a.out
#SBATCH -e logs/%x_%A_%a.err

set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
ROOT="$(cd .. && pwd)"
if [ "$SLURM_ARRAY_TASK_ID" -eq 0 ]; then
  DIR="Fe_base"
else
  DIR="Fe_base_H"
fi
cd "$ROOT/reference/$DIR"
source "$ROOT/hpc/env.sh"
set -u

mpirun -np 1 lmp_mpi -in main.in -log log.lammps
