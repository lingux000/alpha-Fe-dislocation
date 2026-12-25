# The site environment script references variables that may be unset.
# Disable -u while sourcing it, then restore the caller's setting.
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
