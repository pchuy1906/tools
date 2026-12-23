import argparse
import numpy as np
from ase.io import read, write


def make_supercell_for_cutoff(input_poscar, output_poscar, dims_file, cutoff=9.0):
    atoms = read(input_poscar, format="vasp")
    cell = atoms.get_cell()
    volume = atoms.get_volume()

    # Minimum required perpendicular width (2 * cutoff + small safety buffer)
    min_width = 2.0 * cutoff + 0.01

    # Calculate perpendicular heights for a, b, and c
    heights = [
        volume / np.linalg.norm(np.cross(cell[1], cell[2])),
        volume / np.linalg.norm(np.cross(cell[0], cell[2])),
        volume / np.linalg.norm(np.cross(cell[0], cell[1])),
    ]

    # Determine integer replication factors
    nx, ny, nz = [int(np.ceil(min_width / h)) for h in heights]

    print(f"Original perpendicular heights (C): {[round(h, 3) for h in heights]}")
    print(f"Duplication factors (nx, ny, nz): ({nx}, {ny}, {nz})")

    supercell = atoms.repeat((nx, ny, nz))
    new_heights = [h * n for h, n in zip(heights, (nx, ny, nz))]
    print(f"New perpendicular heights (C):      {[round(h, 3) for h in new_heights]}")
    print(f"Total atoms: {len(atoms)} -> {len(supercell)}")

    # Export supercell in VASP 5+ format
    write(output_poscar, supercell, format="vasp", direct=True, sort=True)

    # Write nx, ny, nz to the separate file
    with open(dims_file, "w") as f:
        f.write(f"{nx} {ny} {nz}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Duplicate a POSCAR cell to satisfy a classical force field cutoff."
    )
    parser.add_argument(
        "-i",
        "--input_poscar",
        default="POSCAR",
        help="Input POSCAR file path (default: POSCAR)",
    )
    parser.add_argument(
        "-o",
        "--output_poscar",
        default="POSCAR_supercell",
        help="Output supercell POSCAR file path (default: POSCAR_supercell)",
    )
    parser.add_argument(
        "-d",
        "--dims_file",
        default="supercell_dims.txt",
        help="Output file for nx ny nz dimensions (default: supercell_dims.txt)",
    )
    parser.add_argument(
        "-c",
        "--cutoff",
        type=float,
        default=9.0,
        help="Force field cutoff radius in Angstroms (default: 9.0)",
    )

    args = parser.parse_args()
    make_supercell_for_cutoff(
        input_poscar=args.input_poscar,
        output_poscar=args.output_poscar,
        dims_file=args.dims_file,
        cutoff=args.cutoff,
    )
