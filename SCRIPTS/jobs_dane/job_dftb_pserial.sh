#!/bin/sh

#SBATCH -N 1
#SBATCH -J dftb+
#SBATCH -t 24:00:00
#SBATCH -p pserial
#SBATCH -A impact

nnodes=1
nMPI=1

module load mkl
exe="/usr/workspace/pham20/codes/dane/dftbplus/dftbplus-24.1/build_MPI_Intel/_install/bin/dftb+"
srun -N $nnodes -n $nMPI $exe > DFTB_output
