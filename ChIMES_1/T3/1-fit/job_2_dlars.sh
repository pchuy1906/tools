#!/bin/sh

#SBATCH -N 1
#SBATCH -J dlars
#SBATCH -t 01:00:00
#SBATCH -p pdebug
#SBATCH -A impact
#SBATCH --exclusive

nnodes=1
nMPI=112

max_iter=5001
exe="/usr/workspace/pham20/codes/dane/ChIMES_2025_develop/chimes_lsq//contrib/dlars/src/dlars"

export OMP_NUM_THREADS=1
rm -rf x.txt Ax.txt
srun -N $nnodes -n $nMPI $exe A.txt b.txt dim.txt --lambda=0.0000001  --split_files --algorithm=lasso --normalize=n --iterations=${max_iter} --distributed_solver=y --weights=new_weight.dat >& dlars.01.log
