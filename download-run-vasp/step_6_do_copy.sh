pathChIMESMD="/p/lustre1/pham20/IMPACT/1-ChIMES/ChIMES_1/T0/2-MD"

cwd=`pwd`

for fold in $(ls -1vd calc*/) ; do
    sys_name="${fold#calc_POSCAR_}"
    nfold="$pathChIMESMD/minimize_0_GPa_${sys_name}/run-1"
    mkdir -p  $nfold
    cp $fold/data.lammps_new $nfold/data.lammps
done
