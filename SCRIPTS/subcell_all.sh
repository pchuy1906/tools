for file in $(ls -1vd molecule*.xyz) ; do
    temp="${file#*_}"
    number="${temp%.xyz}"

    sed -i 's/^Molecule [0-9]* (Strict cutoffs from bonds\.dat) | Box: *//' "$file"

    python ~/tools/others/subcell.py \
      --file_xyz $file \
      --cell_type cell_3 \
      --Nx 4 \
      --Ny 4 \
      --Nz 1
    mv bigger_*.xyz super_molecule_${number}.xyz

    echo $file $number

done
