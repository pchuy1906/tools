import argparse
from pathlib import Path
import sys
import numpy as np
from itertools import chain
from ase.data import atomic_masses, atomic_numbers

def parse_arguments() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Generate labels and weights for ChIMES/force-matching training."
    )
    parser.add_argument("--nAtomType", type=int, default=4, help="Number of atom types.")
    parser.add_argument("--nCondensed", type=int, default=10, help="Number of condensed phase frames.")
    parser.add_argument("--wE", type=float, default=200.0, help="Base energy weight.")
    parser.add_argument("--wS", type=float, default=500.0, help="Base stress weight.")
    parser.add_argument("--wE_extra", type=float, default=5.0, help="Extra weight multiplier for selected energy frames.")
    parser.add_argument("--file_id_wE_extra", type=Path, default=Path("aaa.dat"), help="File containing frame IDs for extra energy weight.")
    parser.add_argument("--weight_force_based_on_mass", action="store_true", help="Weight forces based on atomic mass.")
    parser.add_argument("--weight_stress_based_on_value", action="store_true", help="Apply exponential damping based on stress magnitude (default: True)")
    parser.add_argument("--file_xyzf", type=Path, default=Path("aaa.xyzf"), help="Input XYZF trajectory file.")
    return parser.parse_args()


def read_xyz_trajectory(filepath: Path) -> tuple[list[list[str]], list[list[float]]]:
    """Read atomic symbols and stress tensors for each frame in an XYZF file."""
    all_atomic_symbols: list[list[str]] = []
    all_stresses: list[list[float]] = []

    with filepath.open("r", encoding="utf-8") as f:
        while True:
            num_atoms_line = f.readline()
            if not num_atoms_line:
                break

            num_atoms = int(num_atoms_line.strip())
            comment_parts = f.readline().split()

            if not comment_parts or comment_parts[0] != "NON_ORTHO":
                sys.exit(f"Error: Comment line in {filepath} must start with 'NON_ORTHO'.")

            if len(comment_parts) == 17:
                stress = [float(comment_parts[i]) for i in range(10, 16)]
                all_stresses.append(stress)

            frame_symbols: list[str] = []
            for _ in range(num_atoms):
                line = f.readline()
                if not line:
                    break
                parts = line.split()
                if parts:
                    frame_symbols.append(parts[0])

            if frame_symbols:
                all_atomic_symbols.append(frame_symbols)

    return all_atomic_symbols, all_stresses


def generate_molecule_name(atom_types: list[str], atom_counts: list[int]) -> str:
    """Format a chemical formula string from atom types and counts (e.g., C2H6O1)."""
    return "".join(f"{atype}{count}" for atype, count in zip(atom_types, atom_counts))


def compute_stress_damping(
    stress_val: float,
    decay_const: float = 0.0069315,
    weight_stress_based_on_value: bool = True,
) -> float:
    """Compute exponential damping factor for a stress component."""
    if weight_stress_based_on_value:
        return float(np.exp(-decay_const * abs(stress_val)))
    return 1.0


def load_extra_weight_ids(filepath: Path, weight_factor: float) -> set[int]:
    """Load frame IDs that require additional energy weighting."""
    if not filepath.is_file():
        print(f"{filepath} does not exist. Skipping extra energy weighting.")
        return set()

    print(f"Configurations with IDs in {filepath} will be weighted by an extra factor of {weight_factor}.")
    data = np.loadtxt(filepath, dtype=int, ndmin=1)
    return set(data.tolist())


def main() -> None:
    args = parse_arguments()

    ids_more_weight = load_extra_weight_ids(args.file_id_wE_extra, args.wE_extra)

    if not args.file_xyzf.is_file():
        sys.exit(f"Error: Trajectory file '{args.file_xyzf}' does not exist.")

    if args.weight_force_based_on_mass:
        print(f"Forces on atoms will be weighted based on their masses.")

    atomic_symbols_traj, all_stresses = read_xyz_trajectory(args.file_xyzf)
    unique_atomic_symbols = list(set(chain.from_iterable(atomic_symbols_traj)))

    max_mass = max(atomic_masses[atomic_numbers[symbol]] for symbol in unique_atomic_symbols )

    log_file = Path("frames.all.log")
    label_out = Path("label.txt")
    weight_out = Path("new_weight.dat")

    if not log_file.is_file():
        sys.exit(f"Error: Log file '{log_file}' does not exist.")

    with (
        log_file.open("r", encoding="utf-8") as f_log,
        label_out.open("w", encoding="utf-8") as f_label,
        weight_out.open("w", encoding="utf-8") as f_weight,
    ):
        while True:
            header_line = f_log.readline().strip()
            if not header_line:
                break

            # Expected format: "Processing frame <id> on rank <rank>"
            id_frame = int(header_line.split()[2])

            composition_parts = f_log.readline().split()
            atom_types = [composition_parts[2 * j] for j in range(args.nAtomType)]
            atom_counts = [int(composition_parts[2 * j + 1]) for j in range(args.nAtomType)]
            mole_name = generate_molecule_name(atom_types, atom_counts)

            # Skip trailing line for this frame block
            f_log.readline()

            n_atoms = sum(atom_counts)
            frame_symbols = atomic_symbols_traj[id_frame]

            if args.weight_force_based_on_mass and n_atoms != len(frame_symbols):
                sys.exit(f"Error: Atom count mismatch in frame {id_frame} ({n_atoms} vs {len(frame_symbols)}).")

            # 1. Write Force Labels and Weights (3 components: x, y, z per atom)
            for symbol in frame_symbols:
                label_str = f"force_{symbol}_{mole_name}\n"
                f_label.write(label_str * 3)

                if args.weight_force_based_on_mass:
                    a_mass = atomic_masses[atomic_numbers[symbol]]
                    W_FORCE = max_mass / a_mass
                    weight_str = f"{W_FORCE:12.2f} \n"
                else:
                    weight_str = "1.0\n"
                f_weight.write(weight_str * 3)

            # 2. Write Stress Labels and Weights (3x3 tensor flattened = 9 components)
            if id_frame < args.nCondensed:
                sx, sy, sz, sxy, sxz, syz = all_stresses[id_frame]

                stress_labels = [
                    f"dia_stress_{mole_name}", f"stress_xy_{mole_name}", f"stress_xz_{mole_name}",
                    f"stress_xy_{mole_name}", f"dia_stress_{mole_name}", f"stress_yz_{mole_name}",
                    f"stress_xz_{mole_name}", f"stress_yz_{mole_name}", f"dia_stress_{mole_name}",
                ]
                stress_components = [sx, sxy, sxz, sxy, sy, syz, sxz, syz, sz]

                for s_label, s_val in zip(stress_labels, stress_components):
                    f_label.write(f"{s_label}\n")
                    weighted_s = args.wS * compute_stress_damping(s_val, 0.0069315, args.weight_stress_based_on_value)
                    f_weight.write(f"{weighted_s:15.6f} \n")

            # 3. Write Energy Labels and Weights (3 identical entries per frame)
            energy_multiplier = args.wE_extra if id_frame in ids_more_weight else 1.0
            final_energy_weight = (energy_multiplier * args.wE) / float(n_atoms)

            f_label.write(f"energy_{mole_name}\n" * 3)
            f_weight.write(f"{final_energy_weight:15.6f} \n" * 3)


if __name__ == "__main__":
    main()
