#!/bin/bash
# Run time advance then plot pass in directory $1 with $2 MPI ranks (per-rank peak memory via time -l)
cd "$1" || exit 1
MPI=${MPIEXEC:-mpiexec}
EXE=${MUG_EXE:?set MUG_EXE to the MUG_cyl_tearing executable}
date > timing.txt
OMP_NUM_THREADS=1 $MPI -np $2 /usr/bin/time -l $EXE oft.in oft_in.xml > run.log 2>&1 || { echo "RUN FAILED $1"; exit 1; }
date >> timing.txt
sed -i '' 's/^ plot_run=F/ plot_run=T/' oft.in
OMP_NUM_THREADS=1 $MPI -np $2 $EXE oft.in oft_in.xml > plot.log 2>&1 || { echo "PLOT FAILED $1"; exit 1; }
date >> timing.txt
echo "DONE $1"
