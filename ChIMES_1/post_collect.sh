cwd=`pwd`

cd T0/2-MD
    folder_gas=`ls -d gas_*/ | sed 's/\///g'`
    folder_condensed=`ls -d */ | grep -v '^gas_' | sed 's/\///g'`
cd $cwd

for fold in $folder_gas ; do
    fileoutput="FINAL_${fold}.xyzf"
    rm -rf $fileoutput
    for file in $(ls -1vd T*/2-MD/$fold/VASP*/VASP_2_ChIMES.xyzf) ; do
        ls $file
	cat $file >> $fileoutput
    done
done

for fold in $folder_condensed ; do
    fileoutput="FINAL_${fold}.xyzf"
    rm -rf $fileoutput
    for file in $(ls -1vd T*/2-MD/$fold/run*/VASP*/VASP_2_ChIMES.xyzf) ; do
        ls $file
        cat $file >> $fileoutput
    done
done

