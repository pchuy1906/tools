#!/bin/sh

#SBATCH -N 1
#SBATCH -J lsq
#SBATCH -t 01:00:00
#SBATCH -p pdebug
#SBATCH -A impact
#SBATCH --exclusive

src_chimes_lsq="/usr/workspace/pham20/codes/dane/ChIMES_2025_develop/chimes_lsq/"

nnodes=1
nMPI=112
exe="${src_chimes_lsq}/build/chimes_lsq"
date
srun -N $nnodes -n $nMPI $exe  fm_setup.in >& fm_setup.out
date

nAtomType=3
nCondensed=`grep FIRSTALL fm_setup.in  | awk '{print $NF}'`
wE=200
wS=500
file_xyzf=`grep -A1 TRJFILE fm_setup.in | tail -1`

python ~/tools/others/weight_2026_Dec_14.py   \
  --nAtomType             $nAtomType               \
  --nCondensed            $nCondensed              \
  --wE                    $wE                      \
  --wS                    $wS                      \
  --file_id_wE_extra      ID_more_weight.dat        \
  --wE_extra              2.0                       \
  --file_xyzf             ${file_xyzf}             \
  --weight_force_based_on_mass                      \
  &> OUTPUT_WEIGHT

