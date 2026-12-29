# Load the same LAMMPS environment used by mixed_dis/H diffusion jobs.
# The site environment script references variables that may be unset.
_env_had_u=0
case "$-" in
  *u*) _env_had_u=1 ;;
esac
set +u
source /public/software/lammps-2Aug2023-openmpi/env.sh
if [ "$_env_had_u" -eq 1 ]; then set -u; fi
unset _env_had_u

export OMP_NUM_THREADS=1
export LMP_CMD="mpirun -np 1 lmp_mpi"
