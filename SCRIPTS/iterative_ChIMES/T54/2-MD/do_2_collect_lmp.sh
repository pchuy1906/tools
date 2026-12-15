cwd=`pwd`

source /usr/workspace/pham20/python-envs/rzgenie/bin/activate

for fold in $(ls -1vd */run*/ ) ; do
    cd $fold
        pwd
	python ~/tools/others/analyze_lammps_log.py Step
    cd $cwd
done
