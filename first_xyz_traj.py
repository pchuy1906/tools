import argparse
parser = argparse.ArgumentParser(description="Keep the first N atoms of each frame in an XYZ trajectory.")
parser.add_argument("-i", "--input_xyz", default="lammps.xyz", help="Input XYZ file (default: lammps.xyz)")
parser.add_argument("-o", "--output_xyz", default="traj.xyz", help="Output XYZ file (default: traj.xyz)")
parser.add_argument("-k", "--keep_atoms", type=int, default=232, help="Number of atoms to keep per frame (default: 232)")
args = parser.parse_args()
input_xyz  = args.input_xyz
output_xyz = args.output_xyz
keep_atoms = args.keep_atoms

with open(input_xyz, "r") as infile, open(output_xyz, "w") as outfile:
    while True:
        # Read the atom count line (first line of a frame)
        header = infile.readline()
        if not header:
            break  # End of file
        
        header_stripped = header.strip()
        if not header_stripped:
            continue  # Skip any stray blank lines between frames
            
        total_atoms = int(header_stripped)
        comment = infile.readline()  # Second line of the frame
        
        # Write the updated atom count and original comment line
        outfile.write(f"{min(keep_atoms, total_atoms)}\n")
        outfile.write(comment)
        
        # Process all atom lines in the current frame
        for i in range(total_atoms):
            atom_line = infile.readline()
            if i < keep_atoms:
                outfile.write(atom_line)
