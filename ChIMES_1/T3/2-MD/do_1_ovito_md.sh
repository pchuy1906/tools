for file_poscar in $(ls -1vd min*_50_*/run*/VASP/POSCAR ) ; do
    ls $file_poscar
    ovito $file_poscar
done

for file_poscar in $(ls -1vd condensed*/run*/VASP/POSCAR ) ; do
    ls $file_poscar
    ovito $file_poscar
done

