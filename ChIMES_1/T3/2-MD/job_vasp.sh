#!/bin/sh

#SBATCH -N 8
#SBATCH -J interact
#SBATCH -t 01:00:00
#SBATCH -p pdebug
#SBATCH -A impact
#SBATCH --exclusive

export PSM2_KASSIST_MODE="auto"

module load mkl

nnodes=8
nMPI=896

#stype="ambient"
stype="minimize_0_GPa"
element="Bi"

prefix="${stype}_${element}_"

cwd=`pwd` 

for fold in $(ls -1vd ${prefix}*/run*/VASP/) ; do
    cd $fold
        pwd
        
        if compgen -G "*out*" > /dev/null; then
            echo "File containing 'out_VASP' exists."
        else
            srun -N $nnodes -n $nMPI /usr/gapps/emc-vasp/vasp.6.3.0_vtst/bin/vasp_ncl > out_VASP
            touch job_done_vasp
        fi
    
    cd $cwd
done
