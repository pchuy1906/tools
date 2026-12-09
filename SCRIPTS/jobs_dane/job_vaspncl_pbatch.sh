#!/bin/sh

#SBATCH -N 2
#SBATCH -J dft
#SBATCH -t 01:00:00
#SBATCH -p pbatch
#SBATCH -A impact
#SBATCH --exclusive

nnodes=2
nMPI=224

#POTCARpool="/usr/gapps/emc-vasp/pseudopotentials/potpaw_PBE.54"
#POTCARpool="/usr/workspace/pham20/codes/rzwhippet/VASP_potpaw_PBE"

#rm -rf POTCAR
#while read type ; do
#    echo $type
#    cat ${POTCARpool}/${type}/POTCAR >> POTCAR
#done < ntype.dat
    
module load mkl
exe="/usr/gapps/emc-vasp/vasp.6.3.0_vtst/bin/vasp_ncl"
srun -N $nnodes -n $nMPI $exe > out_VASP

