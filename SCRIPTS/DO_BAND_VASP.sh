#!/bin/sh

if [ "$#" -ne 1 ]; then
    echo "ERROR"
    echo "usage: \"do_script.sh  path_to_folder \""
    exit 1
fi

path_to_folder=$1

nfold="22-band"
mkdir $nfold
cp "${path_to_folder}"/{INCAR,POSCAR,POTCAR,CHGCAR} "$nfold"

sed -i '/ICHARG/c\ICHARG = 11' "$nfold/INCAR"
sed -i '/LCHARG/c\LCHARG = .FALSE.' "$nfold/INCAR"

echo "need KPOINT for band structure"
