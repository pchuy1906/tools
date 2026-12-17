cwd=`pwd`

for fold in $(ls -1vd calc*/) ; do
    sys_name="${fold#calc_POSCAR_}"
    cd $fold
        pwd
        python ~/tools/others/xyz_2_lammps.py \
          --file_xyz  VASP_2_ChIMES.xyzf \
          --atom_type Bi Ni U \
          --cell_type NON_ORTHO \
          --use_molecule_id 1 \
          --triclinic_cell

    cd $cwd
done
