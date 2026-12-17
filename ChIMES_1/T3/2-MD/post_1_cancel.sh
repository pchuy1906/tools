for stype in ambient minimize_0_GPa ; do
    for element in Ni; do
        prefix="${stype}_${element}_"
        cwd=`pwd` 
        for fold in $(ls -1vd ${prefix}*/run*/VASP/) ; do
            cd $fold
                pwd
                if compgen -G "*out*" > /dev/null; then
                    echo "File containing 'out_VASP' exists."
                else
                    #JOB_ID=`head -1 JOB_ID | awk '{print $4}'`
                    #scancel ${JOB_ID}
                    sbatch /g/g92/pham20/tools/others/SCRIPTS/JOBS_DANE/job_vaspncl_pbatch.sh &> JOB_ID
                fi
            cd $cwd
        done
    done
done
