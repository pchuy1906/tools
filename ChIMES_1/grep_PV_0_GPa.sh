for molecule in TATB llm105 ; do
    echo "####"
    for file in $(ls -1vd T*/2-MD/*_${molecule}_0_GPa/run-1/VASP/VASP*xyzf ) ; do
	echo $file
        grep NON $file
    done
    echo "####"

done

#for sfold in condensed_TATB_extreme_5000K_4.0gcm3 co_Temp_6500 ; do
#    echo "####"
#    for file in $(ls -1vd T*/2-MD/$sfold/run-1/VASP/VASP*xyzf ) ; do
#        echo $file
#        grep NON $file
#    done
#    echo "####"
#done
