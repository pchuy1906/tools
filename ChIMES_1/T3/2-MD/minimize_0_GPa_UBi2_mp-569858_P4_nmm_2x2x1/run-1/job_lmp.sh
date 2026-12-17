#!/bin/sh

#SBATCH -N 1
#SBATCH -J LMP
#SBATCH -t 01:00:00
#SBATCH -p pdebug
#SBATCH -A impact
#SBATCH --exclusive

export PSM2_KASSIST_MODE="auto"

nnodes=1
nMPI=112

exe="/usr/workspace/pham20/codes/dane/ChIMES_2026_03/chimes_calculator/etc/lmp/exe/lmp_mpi_chimes"

srun -N $nnodes -n $nMPI $exe -in in.lammps > out.lammps

touch job_done_lmp
