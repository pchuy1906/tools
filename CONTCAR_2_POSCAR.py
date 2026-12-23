import argparse
import spglib
from ase import Atoms
from ase.io import read, write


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

  symmetrize_poscar(args.input, args.output, args.symprec)
