#!/bin/bash
#SBATCH --job-name=mixed_H
#SBATCH -p batch
#SBATCH -q batch
#SBATCH --no-requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH -o logs/%x_%A_%a.out
#SBATCH -e logs/%x_%A_%a.err

set -e
cd "$SLURM_SUBMIT_DIR"
ROOT="$(cd .. && pwd)"
source "$ROOT/hpc/env.sh"
set -u

LINE=$(tail -n +2 tasklist.csv | tr -d '\r' | sed -n "$((SLURM_ARRAY_TASK_ID + 1))p")
if [ -z "$LINE" ]; then
  echo "no task for array index $SLURM_ARRAY_TASK_ID" >&2
  exit 2
fi
IFS=, read -r task_id angle n_sites chunk_file result_file <<< "$LINE"

bash "$ROOT/hpc/run_chunk.sh" "$angle" "$chunk_file" "$result_file"
