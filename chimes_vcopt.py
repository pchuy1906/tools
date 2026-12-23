import argparse
from ase.calculators.chimes_ase import ChIMES
from ase.filters import FrechetCellFilter
from ase.io import read, write
from ase.optimize import BFGS
from ase.units import GPa

parser = argparse.ArgumentParser(description='ChIMES variable-cell optimization with external pressure')
parser.add_argument("--input", default='POSCAR', help='Input POSCAR file (default: POSCAR)')
parser.add_argument("--output", default='CONTCAR', help='Output optimized structure file (default: CONTCAR)')
parser.add_argument("--params", default='../ChIMES_params_2026_July_13.txt', help='ChIMES parameter file')
parser.add_argument("--pressure", type=float, default=0.0, help='Target external pressure in GPa (default: 0.0)')
parser.add_argument("--fmax", type=float, default=0.01, help='Force/stress convergence threshold in eV/A (default: 0.01)')
args = parser.parse_args()

# Read structure and attach ChIMES calculator
atoms = read(args.input, format='vasp')
calc = ChIMES(args.params)
atoms.calc = calc

# Convert target pressure from GPa to ASE internal units (eV/A^3)
# Positive scalar_pressure corresponds to compression (equivalent to VASP PSTRESS)
target_pressure = args.pressure * GPa
cell_filter = FrechetCellFilter(atoms, scalar_pressure=target_pressure)

# Run optimization
opt = BFGS(cell_filter, trajectory='opt.traj', logfile='opt.log')
opt.run(fmax=args.fmax)

# Export relaxed structure in VASP format
write(args.output, atoms, format='vasp', direct=True, sort=True)

energy = atoms.get_potential_energy()
enthalpy = energy + target_pressure * atoms.get_volume()
print(f"Optimization complete at {args.pressure} GPa.")
print(f"Final potential energy: {energy:.6f} eV")
print(f"Final enthalpy (E + PV): {enthalpy:.6f} eV")
