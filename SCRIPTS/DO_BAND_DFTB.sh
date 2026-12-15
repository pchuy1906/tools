#!/bin/sh

if [ "$#" -ne 1 ]; then
    echo "ERROR"
    echo "usage: \"do_script.sh  path_to_folder \""
    exit 1
fi

path_to_folder=$1

nfold="22-band"
mkdir $nfold
cp "${path_to_folder}"/{charges.bin,dftb_in.hsd,STRUCTURE.vasp} "$nfold"
sed -i 's/ReadInitialCharges = No/ReadInitialCharges = Yes/g' $nfold/dftb_in.hsd
sed -i 's/MaxSCCIterations = 500/MaxSCCIterations = 1/g' $nfold/dftb_in.hsd

echo "need KPOINT for band structure"
