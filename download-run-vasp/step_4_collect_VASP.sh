cwd=`pwd`

fileoutput="all.xyzf"
rm -rf $fileoutput

for fold in $(ls -1vd calc*/) ; do
    cd $fold
        pwd
        python ~/tools/others/VASP_2_ChIMES.py \
          --file_VASP_OUTCAR OUTCAR \
          --file_VASP_POSCAR POSCAR \
          --cell_type        NON_ORTHO \
          --export_stress 
        cat VASP_2_ChIMES.xyzf >> $cwd/$fileoutput

    cd $cwd
done
