#!/bin/sh
#SBATCH -N 8
#SBATCH -J dft
#SBATCH -t 01:00:00
#SBATCH -p pbatch
#SBATCH -A tun2dmat
#SBATCH --exclusive

nnodes=8
nMPI=896

module load mkl
exe="/usr/gapps/emc-vasp/vasp.6.3.0_vtst/bin/vasp_ncl"
srun -N $nnodes -n $nMPI $exe > out_VASP

