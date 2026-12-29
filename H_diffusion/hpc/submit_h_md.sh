#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
if [ ! -f tasklist.csv ]; then
  echo "missing tasklist.csv; run common/prepare_case.py first" >&2
  exit 2
fi
N=$(($(wc -l < tasklist.csv) - 1))
if [ "$N" -le 0 ]; then
  echo "No MD tasks"
  exit 0
fi
sbatch --array=0-$((N - 1)) run_h_md.slurm
