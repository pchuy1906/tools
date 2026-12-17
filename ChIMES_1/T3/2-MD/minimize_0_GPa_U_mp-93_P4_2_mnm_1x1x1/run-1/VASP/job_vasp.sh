#!/bin/sh

#SBATCH -N 8
#SBATCH -J interact
#SBATCH -t 04:00:00
#SBATCH -p pbatch
#SBATCH -A tun2dmat
#SBATCH --exclusive

export PSM2_KASSIST_MODE="auto"

module load mkl

nnodes=8
nMPI=896

srun -N $nnodes -n $nMPI /usr/gapps/emc-vasp/vasp.6.3.0_vtst/bin/vasp_ncl > out_VASP

touch job_done_vasp