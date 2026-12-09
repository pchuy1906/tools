#!/bin/sh

#SBATCH -N 1
#SBATCH -J dftb+
#SBATCH -t 01:00:00
#SBATCH -p pdebug
#SBATCH -A impact
#SBATCH --exclusive

nnodes=1
nMPI=16
nOMP=7

module load mkl
exe="/usr/workspace/pham20/codes/dane/dftbplus/dftbplus-24.1/build_MPI_Intel/_install/bin/dftb+"

ulimit -s unlimited
export OMP_NUM_THREADS=$nOMP
export MKL_NUM_THREADS=$nOMP
#srun -N $nnodes -n $nMPI $exe > DFTB_output
srun -N $nnodes -n $nMPI -c $nOMP --cpu-bind=cores $exe > DFTB_output

