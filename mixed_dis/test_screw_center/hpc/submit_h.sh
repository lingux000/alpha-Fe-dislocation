#!/bin/bash
set -e
cd "$(dirname "$0")"
N=$(($(wc -l < tasklist.csv)-1))
if [ "$N" -le 0 ]; then echo 'No H tasks'; exit 0; fi
sbatch --array=0-$((N-1)) h_sites.slurm
