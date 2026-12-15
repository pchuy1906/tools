cwd=`pwd`

n=$(ls -d T* | sed 's/T//' | sort -n | tail -1)
nnext=$(($n+1))

mkdir T${nnext}

mkdir T${nnext}/0-data

cp -rf T${n}/0-data/AE_compute.dat                                               T${nnext}/0-data

rm -rf T${nnext}/0-data/SCAN_condensed_add.xyz
cp T${n}/0-data/config_label.txt T${nnext}/0-data/config_label.txt
for file in $(ls -1vd T${n}/2-MD/*/run-*/VASP*/VASP_2_ChIMES.xyzf ) ; do
    cat $file >> T${nnext}/0-data/SCAN_condensed_add.xyz
    echo $file >> T${nnext}/0-data/config_label.txt
done

cp -rf  T${n}/0-data/SCAN_condensed.xyz                                          T${nnext}/0-data/SCAN_condensed_current.xyz
cat T${n}/0-data/SCAN_condensed.xyz T${nnext}/0-data/SCAN_condensed_add.xyz >    T${nnext}/0-data/SCAN_condensed.xyz

cat T${n}/2-MD/gas_*/VASP*/VASP_2_ChIMES.xyzf T${n}/3-*/input.xyzfe         >    T${nnext}/0-data/SCAN_gas_add.xyz
cp -rf T${n}/0-data/SCAN_gas.xyz                                                 T${nnext}/0-data/SCAN_gas_current.xyz
cat T${n}/0-data/SCAN_gas.xyz T${nnext}/0-data/SCAN_gas_add.xyz             >    T${nnext}/0-data/SCAN_gas.xyz


cp -rf T${n}/0-data/*.sh                                                         T${nnext}/0-data
cd T${nnext}/0-data
    ./do_1_substract_AE.sh
    ./do_2_check_conditions.sh
cd ../../

mkdir T${nnext}/1-fit
cp -rf T${n}/1-fit/*.sh         T${nnext}/1-fit

mkdir T${nnext}/2-MD
cp -rf T${n}/2-MD/*.sh          T${nnext}/2-MD/
