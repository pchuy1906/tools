import os
import numpy as np
from mp_api.client import MPRester
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.io.ase import AseAtomsAdaptor
from ase.io import write

API_KEY = os.environ.get("MP_API_KEY", "33591pzNyketriRziIJDoBVEHhiX6VLw")
MIN_LENGTH = 5.0  # Minimum cell length in Angstroms
ELEMENT_ORDER = ["Bi", "Ni", "U"]  # Desired POSCAR atom order

# All unary, binary, and ternary subsystems in U-Ni-Bi
CHEMSYS_LIST = ["U", "Ni", "Bi", "U-Ni", "U-Bi", "Ni-Bi", "U-Ni-Bi"]

def sort_atoms_by_order(atoms, order):
    """Reorder ASE Atoms object according to a custom element list."""
    rank = {el: idx for idx, el in enumerate(order)}
    sorted_indices = sorted(range(len(atoms)), key=lambda i: rank[atoms[i].symbol])
    return atoms[sorted_indices]

with MPRester(API_KEY) as mpr:
    docs = mpr.materials.summary.search(
        chemsys=CHEMSYS_LIST,
        fields=["material_id", "formula_pretty", "symmetry", "energy_above_hull", "structure"]
    )

    print(f"Found {len(docs)} total structures across U-Ni-Bi subsystems.\n")

    for doc in docs:
        mp_id = doc.material_id
        formula = doc.formula_pretty
        sg = doc.symmetry.symbol.replace("/", "_")
        e_hull = doc.energy_above_hull

        # 1. Get conventional cell and standardize lattice orientation
        conv_struct = SpacegroupAnalyzer(doc.structure).get_conventional_standard_structure()
        atoms = AseAtomsAdaptor.get_atoms(conv_struct)
        atoms.set_cell(atoms.cell.standard_form()[0], scale_atoms=True)
        atoms.wrap()

        # 2. Repeat only axes <= 5.0 C so all lattice vectors are > 5.0 C
        lengths = atoms.cell.lengths()
        multipliers = np.ceil((MIN_LENGTH + 1e-6) / lengths).astype(int)
        supercell = atoms.repeat(multipliers)

        # 3. Sort atoms strictly as Bi -> Ni -> U
        supercell = sort_atoms_by_order(supercell, ELEMENT_ORDER)

        # 4. Write POSCAR with sort=False to preserve Bi, Ni, U order
        mult_str = "x".join(map(str, multipliers))
        filename = f"POSCAR_{formula}_{mp_id}_{sg}_{mult_str}"
        write(filename, supercell, format="vasp", direct=True, sort=False)

        new_lengths = supercell.cell.lengths()
        present_els = [el for el in ELEMENT_ORDER if el in supercell.get_chemical_symbols()]
        print(
            f"Saved {filename} | Order: {' '.join(present_els)} | "
            f"Atoms: {len(supercell)} | Cell: ({new_lengths[0]:.2f}, {new_lengths[1]:.2f}, {new_lengths[2]:.2f}) C | "
            f"E_hull: {e_hull:.4f} eV/atom"
        )
