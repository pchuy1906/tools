source /usr/workspace/pham20/python-envs/rzgenie/bin/activate

python  ~/tools/others/id_more_weight_energy.py &> ID_more_weight.dat

file_xyz="../0-data/subtract_atomic_energy_all.xyz"
atom_types="C H N O"
polynomial_orders="12 8 3"
cutoff_distances="6 5 4"

python ~/tools/others/gen_fm_setup_ase_2.py  \
--file_xyz ${file_xyz}  \
--atom_types ${atom_types}  \
--polynomial_orders ${polynomial_orders}  \
--cutoff_distances ${cutoff_distances} \
--delta_penalty 0.16 \
&> OUTPUT_0

mv _fm_setup.in fm_setup.in

nnodes=3
nMPI=336
queue="pdebug"
bank="ecopper"
#bank="wbronze"
stime="01:00:00"
src_chimes_lsq="/usr/workspace/pham20/codes/rzwhippet/chimes_lsq_2026_04_17/"
[ -d "$src_chimes_lsq" ] || { echo "src_chimes_lsq missing"; exit 1; }


cat > job_1_chimes_lsq.sh << EOF
#!/bin/sh

#SBATCH -N $nnodes
#SBATCH -J lsq
#SBATCH -t $stime
#SBATCH -p $queue
#SBATCH -A $bank
#SBATCH --exclusive

module load python/3.12.2

src_chimes_lsq="$src_chimes_lsq"

nnodes=$nnodes
nMPI=$nMPI
exe="\${src_chimes_lsq}/build/chimes_lsq"
date
srun -N \$nnodes -n \$nMPI \$exe  fm_setup.in >& fm_setup.out
date

nAtomType=4
nCondensed=\`grep FIRSTALL fm_setup.in  | awk '{print \$NF}'\`
wE=200
wS=2000
file_xyzf=\`grep -A1 TRJFILE fm_setup.in | tail -1\`

python ~/tools/others/weight_2026_Nov_9.py   \\
  --nAtomType             \$nAtomType               \\
  --nCondensed            \$nCondensed              \\
  --wE                    \$wE                      \\
  --wS                    \$wS                      \\
  --file_id_more_weight   ID_more_weight.dat        \\
  --wE_more               10.0                      \\
  --more_force_H                                    \\
  --file_xyzf             \${file_xyzf}             \\
  --w_force_H_more        20.0                      \\
  &> OUTPUT_WEIGHT
EOF

sbatch job_1_chimes_lsq.sh &> JOB_ID_1




##############################################################
stime="04:00:00"
#queue="pbatch"
max_iter=9001

cat > job_2_dlars.sh << EOF
#!/bin/sh

#SBATCH -N $nnodes
#SBATCH -J dlars
#SBATCH -t $stime
#SBATCH -p $queue
#SBATCH -A $bank
#SBATCH --exclusive

nnodes=$nnodes
nMPI=$nMPI

max_iter=$max_iter
exe="$src_chimes_lsq/contrib/dlars/src/dlars"

export OMP_NUM_THREADS=1
rm -rf x.txt Ax.txt
srun -N \$nnodes -n \$nMPI \$exe A.txt b.txt dim.txt --lambda=0.0000001  --split_files --algorithm=lasso --normalize=n --iterations=\${max_iter} --distributed_solver=y --weights=new_weight.dat >& dlars.01.log
EOF
JOBID=`tail -1 JOB_ID_1 | awk '{print $NF}'`
sbatch  --dependency=afterany:$JOBID job_2_dlars.sh &> JOB_ID_2


cat > job_3_dlars_restart.sh << EOF
#!/bin/sh

#SBATCH -N $nnodes
#SBATCH -J dlars
#SBATCH -t $stime
#SBATCH -p $queue
#SBATCH -A $bank
#SBATCH --exclusive

nnodes=$nnodes
nMPI=$nMPI

nrun=\`ls dlars.*.log | wc | awk '{print \$1}'\`
mv dlars.01.log dlars.\${nrun}.log
max_iter=$max_iter
exe="$src_chimes_lsq/contrib/dlars/src/dlars"

export OMP_NUM_THREADS=1
rm -rf x.txt Ax.txt

~/tools/others/SCRIPTS/do_restart_dlar_error.sh

srun -N \$nnodes -n \$nMPI \$exe A.txt b.txt dim.txt --lambda=0.0000001  --split_files --restart=restart --algorithm=lasso --normalize=n --iterations=\${max_iter} --distributed_solver=y --weights=new_weight.dat >& dlars.01.log
EOF

JOBID=`tail -1 JOB_ID_2 | awk '{print $NF}'`
#sbatch  --dependency=afterany:$JOBID job_3_dlars_restart.sh &> JOB_ID_3

