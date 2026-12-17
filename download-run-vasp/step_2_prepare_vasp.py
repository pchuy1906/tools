import os
import glob
import numpy as np
from ase.io import read

# Directory containing POTCAR_Bi, POTCAR_Ni, POTCAR_U
POTCAR_DIR = "/usr/workspace/impact-ldrd/Atomistic_Simulations/VASP_setup"

# Target k-point spacing in inverse Angstroms
KSPACING_TARGET = 0.15

# Initial magnetic moments along z (in Bohr magnetons) per element for LSORBIT = .TRUE.
INIT_MAGMOM = {
    "Bi": (0.0, 0.0, 0.0),
    "Ni": (0.0, 0.0, 1.0),
    "U":  (0.0, 0.0, 2.0),
}

UNIFIED_INCAR_TEMPLATE = """SYSTEM = {system_name}
PREC = Accurate
ENCUT = 500
EDIFF = 1.00e-06
ALGO = Normal
AMIX = 0.1
BMIX = 0.0001
AMIX_MAG = 0.4
BMIX_MAG = 0.0001
GGA = PE
GGA_COMPAT = .FALSE.

# Spin-Orbit Coupling & Magnetism (requires vasp_ncl)
LSORBIT = .TRUE.
LMAXMIX = 6
LORBIT = 11
MAGMOM = {magmom_str}

# Smearing & Integration (consistent across all phases)
ISMEAR = 0
SIGMA = 0.05
ADDGRID = .TRUE.
LASPH = .TRUE.
LREAL = .FALSE.

# Static Single-Point Calculation
NSW = 0
IBRION = -1
NELM = 20000
NELMIN = 2
LVTOT = .FALSE.
LWAVE = .FALSE.
LCHARG = .FALSE.

# Parallelization (adjust KPAR/NPAR to match your node core count)
KPAR = 8
NPAR = 4
"""

def get_species_blocks(atoms):
    """Return ordered list of (element_symbol, count) matching contiguous POSCAR blocks."""
    symbols = atoms.get_chemical_symbols()
    if not symbols:
        return []
    groups = []
    curr_sym = symbols[0]
    count = 1
    for sym in symbols[1:]:
        if sym == curr_sym:
            count += 1
        else:
            groups.append((curr_sym, count))
            curr_sym = sym
            count = 1
    groups.append((curr_sym, count))
    return groups

def write_potcar(atoms, output_potcar_path, potcar_dir=POTCAR_DIR):
    """Concatenate POTCAR_<Element> files in the exact species order of the POSCAR."""
    groups = get_species_blocks(atoms)
    species_order = [sym for sym, _ in groups]

    # Guard against fragmented duplicate blocks (e.g., Bi, Ni, Bi)
    if len(species_order) != len(set(species_order)):
        raise ValueError(f"Non-contiguous species blocks found in POSCAR: {species_order}")

    with open(output_potcar_path, "wb") as outfile:
        for sym in species_order:
            src_potcar = os.path.join(potcar_dir, f"POTCAR_{sym}")
            if not os.path.isfile(src_potcar):
                raise FileNotFoundError(f"Missing pseudopotential file: {src_potcar}")
            with open(src_potcar, "rb") as infile:
                outfile.write(infile.read())
    return species_order

def write_kpoints(atoms, filepath, kspacing=0.15):
    """Generate a Gamma-centered Monkhorst-Pack KPOINTS file based on reciprocal cell lengths."""
    rec_lengths = np.linalg.norm(atoms.cell.reciprocal() * 2 * np.pi, axis=1)
    kmesh = np.maximum(1, np.ceil(rec_lengths / kspacing).astype(int))

    kpoints_content = (
        f"Automatic Gamma-centered mesh (kspacing ~ {kspacing} A^-1)\n"
        "0\n"
        "Gamma\n"
        f"  {kmesh[0]}  {kmesh[1]}  {kmesh[2]}\n"
        "  0  0  0\n"
    )
    with open(filepath, "w") as f:
        f.write(kpoints_content)
    return kmesh

def build_magmom_string(atoms):
    """Build compressed VASP MAGMOM string (3 components per atom for LSORBIT=.TRUE.)."""
    groups = get_species_blocks(atoms)
    parts = []
    for sym, cnt in groups:
        mx, my, mz = INIT_MAGMOM.get(sym, (0.0, 0.0, 0.0))
        parts.append(f"{cnt}*{mx:.1f} {cnt}*{my:.1f} {cnt}*{mz:.1f}")
    return " ".join(parts)

def process_poscars(poscar_pattern="POSCAR_*"):
    poscar_files = sorted(glob.glob(poscar_pattern))
    if not poscar_files:
        print(f"No files matched '{poscar_pattern}'")
        return

    for poscar_path in poscar_files:
        if os.path.isdir(poscar_path):
            continue

        atoms = read(poscar_path, format="vasp")
        base_name = os.path.basename(poscar_path)
        run_dir = f"calc_{base_name}"
        os.makedirs(run_dir, exist_ok=True)

        # 1. Write POSCAR
        atoms.write(os.path.join(run_dir, "POSCAR"), format="vasp", direct=True, sort=False)

        # 2. Write concatenated POTCAR matching exact POSCAR element order
        species_order = write_potcar(atoms, os.path.join(run_dir, "POTCAR"))

        # 3. Write unified INCAR
        magmom_str = build_magmom_string(atoms)
        incar_text = UNIFIED_INCAR_TEMPLATE.format(
            system_name=base_name,
            magmom_str=magmom_str
        )
        with open(os.path.join(run_dir, "INCAR"), "w") as f:
            f.write(incar_text)

        # 4. Write KPOINTS
        kmesh = write_kpoints(atoms, os.path.join(run_dir, "KPOINTS"), kspacing=KSPACING_TARGET)

        print(
            f"Prepared {run_dir}/ | Species: {' '.join(species_order)} | "
            f"Atoms: {len(atoms)} | K-mesh: {kmesh[0]}x{kmesh[1]}x{kmesh[2]}"
        )

if __name__ == "__main__":
    process_poscars("POSCAR_*")

