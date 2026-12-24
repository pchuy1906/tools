import argparse
import spglib
import numpy as np
from ase import Atoms
from ase.io import read, write


def symmetrize_poscar_clean_in_place(input_file: str, output_file: str, symprec: float = 1e-3):
  atoms = read(input_file, format="vasp")
  cell_arr = atoms.get_cell().array
  scaled = atoms.get_scaled_positions()
  numbers = atoms.get_atomic_numbers()

  cell = (cell_arr, scaled, numbers)
  dataset = spglib.get_symmetry_dataset(cell, symprec=symprec)
  if dataset is None:
    raise RuntimeError(
        f"Could not detect symmetry with symprec={symprec}. Try increasing"
        " symprec."
    )

  spg_symbol = dataset.international
  spg_number = dataset.number
  rotations = dataset.rotations
  translations = dataset.translations

  # Average each atom over symmetry operations that map it onto itself
  cleaned_scaled = np.zeros_like(scaled)
  for i in range(len(scaled)):
    mapped = np.einsum("nij,j->ni", rotations, scaled[i]) + translations
    diffs = mapped - scaled[i]
    diffs -= np.round(diffs)
    self_ops = np.linalg.norm(diffs, axis=1) < symprec
    cleaned_scaled[i] = (scaled[i] + diffs[self_ops].mean(axis=0)) % 1.0

  # Zero out tiny off-diagonal noise (< symprec) and average equal axes
  cleaned_cell = np.where(np.abs(cell_arr) < symprec, 0.0, cell_arr)

  clean_atoms = Atoms(
      numbers=numbers,
      scaled_positions=cleaned_scaled,
      cell=cleaned_cell,
      pbc=True,
  )

  write(output_file, clean_atoms, format="vasp", direct=True, vasp5=True)
  print(f"Detected space group: {spg_symbol} (#{spg_number})")
  print(f"Saved symmetrized POSCAR to: {output_file}")



def symmetrize_poscar(input_file: str, output_file: str, symprec: float = 1e-3):
  atoms = read(input_file, format="vasp")

  # Prepare spglib cell tuple: (lattice, scaled_positions, atomic_numbers)
  cell = (
      atoms.get_cell().array,
      atoms.get_scaled_positions(),
      atoms.get_atomic_numbers(),
  )

  # Refine cell to ideal symmetry
  refined = spglib.refine_cell(cell, symprec=symprec)
  if refined is None:
    raise RuntimeError(
        f"Could not detect symmetry with symprec={symprec}. Try increasing"
        " symprec."
    )

  lattice, scaled_positions, numbers = refined
  dataset = spglib.get_symmetry_dataset(cell, symprec=symprec)
  spg_symbol = dataset.international
  spg_number = dataset.number

  clean_atoms = Atoms(
      numbers=numbers,
      scaled_positions=scaled_positions,
      cell=lattice,
      pbc=True,
  )

  # Write clean VASP 5 POSCAR (direct coordinates, high precision, no velocities)
  write(output_file, clean_atoms, format="vasp", direct=True, vasp5=True)
  print(f"Detected space group: {spg_symbol} (#{spg_number})")
  print(f"Saved symmetrized POSCAR to: {output_file}")


if __name__ == "__main__":
  parser = argparse.ArgumentParser(
      description="Symmetrize a VASP CONTCAR/POSCAR using spglib and ASE."
  )
  parser.add_argument(
      "-i",
      "--input",
      default="CONTCAR",
      help="Input CONTCAR or POSCAR file (default: CONTCAR)",
  )
  parser.add_argument(
      "-o",
      "--output",
      default="POSCAR_sym",
      help="Output POSCAR file (default: POSCAR_sym)",
  )
  parser.add_argument(
      "--symprec",
      type=float,
      default=1e-3,
      help="Symmetry tolerance in Angstroms (default: 1e-3)",
  )
  args = parser.parse_args()

  #symmetrize_poscar(args.input, args.output, args.symprec)
  symmetrize_poscar_clean_in_place(args.input, args.output, args.symprec)
