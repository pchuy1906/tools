#!/bin/sh

#SBATCH -N 3
#SBATCH -J lsq
#SBATCH -t 01:00:00
#SBATCH -p pdebug
#SBATCH -A ecopper
#SBATCH --exclusive

module load python/3.12.2

src_chimes_lsq="/usr/workspace/pham20/codes/rzwhippet/chimes_lsq_2026_04_17/"

nnodes=3
nMPI=336
exe="${src_chimes_lsq}/build/chimes_lsq"
date
srun -N $nnodes -n $nMPI $exe  fm_setup.in >& fm_setup.out
date

nAtomType=4
nCondensed=`grep FIRSTALL fm_setup.in  | awk '{print $NF}'`
wE=200
wS=2000
file_xyzf=`grep -A1 TRJFILE fm_setup.in | tail -1`

python ~/tools/others/weight_2026_Nov_9.py   \
  --nAtomType             $nAtomType               \
  --nCondensed            $nCondensed              \
  --wE                    $wE                      \
  --wS                    $wS                      \
  --file_id_more_weight   ID_more_weight.dat        \
  --wE_more               10.0                      \
  --more_force_H                                    \
  --file_xyzf             ${file_xyzf}             \
  --w_force_H_more        20.0                      \
  &> OUTPUT_WEIGHT
