cwd=`pwd`
for fold in $(ls -1vd calc*/) ; do
    cd $fold
        pwd
        sbatch ~/tools/others/SCRIPTS/jobs_dane/job_vaspncl_pbatch.sh &> JOB_ID
    cd $cwd
done
