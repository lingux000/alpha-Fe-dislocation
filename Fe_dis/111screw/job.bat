::mpirun -np 1 lmp_mpi  -sf gpu -pk gpu 1 -in main.in
mpiexec -np 4 lmp -in main.in
@cmd /k