#!/bin/sh

#SBATCH -N 3
#SBATCH -J dlars
#SBATCH -t 04:00:00
#SBATCH -p pdebug
#SBATCH -A ecopper
#SBATCH --exclusive

nnodes=3
nMPI=336

nrun=`ls dlars.*.log | wc | awk '{print $1}'`
mv dlars.01.log dlars.${nrun}.log
max_iter=9001
exe="/usr/workspace/pham20/codes/rzwhippet/chimes_lsq_2026_04_17//contrib/dlars/src/dlars"

export OMP_NUM_THREADS=1
rm -rf x.txt Ax.txt

~/tools/others/SCRIPTS/do_restart_dlar_error.sh

srun -N $nnodes -n $nMPI $exe A.txt b.txt dim.txt --lambda=0.0000001  --split_files --restart=restart --algorithm=lasso --normalize=n --iterations=${max_iter} --distributed_solver=y --weights=new_weight.dat >& dlars.01.log
