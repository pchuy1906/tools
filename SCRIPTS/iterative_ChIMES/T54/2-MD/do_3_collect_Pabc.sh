cwd=`pwd`

source /usr/workspace/pham20/python-envs/rzgenie/bin/activate

for molecule in TATB llm105 ; do
    file_output="Pabc_${molecule}.dat"
    rm -rf ${file_output}
    for press in -1 0 1 2 3 4 5 6 7 8 9 10 20 30 40 50 ; do
        fold="min_vc_1_${molecule}_${press}_GPa"
        cd $fold/run-1
	    pwd
            python ~/tools/others/analyze_lammps_log.py Step
	    line="$press"
	    for quantity in Cella Cellb Cellc CellAlpha CellBeta CellGamma ; do
		file="AAA_${quantity}.dat"
		aaa=`tail -1 $file | awk '{print $2}'`
		line=`echo $line $aaa`
	    done
	    echo $line >> $cwd/${file_output}
        cd $cwd
    done
done
