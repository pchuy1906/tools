file_output="good.xyz"
rm -rf $file_output

prefix="super_molecule"
nall=0
for file in $(ls -1vd ${prefix}*.xyz) ; do
    natom=`head -1 $file | awk '{print $1}'`
    tail -$natom $file >> $file_output
    echo $file $natom
    nall=$(($nall+$natom))
done

echo $nall > HEAD
awk 'NR==2 {print; exit}' ${prefix}_1.xyz >> HEAD

cat HEAD $file_output > TMP
mv TMP $file_output
