input_xyz = "lammps.xyz"
output_xyz = "traj.xyz"
keep_atoms = 232
keep_atoms = 928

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
