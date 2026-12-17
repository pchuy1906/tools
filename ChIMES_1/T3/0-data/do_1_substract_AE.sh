fileAE="AE_compute.dat"

module load python/3.12.2

fileXYZ_condensed="DFT_condensed.xyz"
python ~/tools/others/subtract_atomic_xyzfe_general.py \
  --file_xyz            ${fileXYZ_condensed} \
  --file_atomic_energy  ${fileAE} \
  --atom_type           Bi Ni U \
  --cell_type           NON_ORTHO 
