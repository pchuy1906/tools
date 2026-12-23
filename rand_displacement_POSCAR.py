import argparse
from ase.io import read, write
import numpy as np


def rattle_poscar(input_file, output_file, max_disp):
    # 1. Read the input POSCAR file
    atoms = read(input_file, format="vasp")

    # 2. Randomly shift x, y, and z independently within [-max_disp, max_disp] Angstroms
    displacements = np.random.uniform(-max_disp, max_disp, size=(len(atoms), 3))
    atoms.positions += displacements

    # 3. Export to the output POSCAR file
    write(output_file, atoms, format="vasp", vasp5=True, direct=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Randomly displace atoms in a VASP POSCAR file."
    )
    parser.add_argument(
        "-i", "--input", default="POSCAR", help="Input POSCAR file (default: POSCAR)"
    )
    parser.add_argument(
        "-o", "--output", default="POSCAR_rattle", help="Output POSCAR file (default: POSCAR_rattle)"
    )
    parser.add_argument(
        "-d", "--max-disp", type=float, default=0.1, help="Maximum displacement in Angstroms (default: 0.1)"
    )

    args = parser.parse_args()
    rattle_poscar(args.input, args.output, args.max_disp)
