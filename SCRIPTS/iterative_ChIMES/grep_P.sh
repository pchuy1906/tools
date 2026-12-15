cwd=`pwd`

source /usr/workspace/pham20/python-envs/rzgenie/bin/activate

for molecule in TATB llm105; do
    for press in Pxx Pyy Pzz Pxy Pxz Pyz ; do
	echo $press
	xmgrace_cmd="xmgrace "
        for fold in $(ls -1vd T*/2-MD/minimize*_${molecule}_0_GPa/run-1/) ; do
    	    cd $fold
    	        python ~/tools/others/analyze_lammps_log.py Step &> _OUTPUT
    	    cd $cwd
    	    xmgrace_cmd="${xmgrace_cmd} $fold/AAA_${press}.dat"
        done
         ${xmgrace_cmd}
    done
done

