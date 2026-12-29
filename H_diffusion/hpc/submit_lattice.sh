#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
sbatch run_lattice.slurm
