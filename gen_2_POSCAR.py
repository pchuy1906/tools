import argparse


parser = argparse.ArgumentParser(
    description="Convert a DFTB+ .gen file to a VASP POSCAR file."
)
parser.add_argument(
    "-i",
    "--file_input",
    type=str,
    default="geo_end.gen",
    help="Input DFTB+ .gen file (default: geo_end.gen)",
)
parser.add_argument(
    "-o",
    "--file_output",
    type=str,
    default="POSCAR",
    help="Output VASP POSCAR file (default: POSCAR)",
)

args = parser.parse_args()
file_input  = args.file_input
file_output = args.file_output

from ase.io import read, write

atoms = read(file_input, format="gen")

write(file_output, atoms, format="vasp", direct=True, sort=True)

