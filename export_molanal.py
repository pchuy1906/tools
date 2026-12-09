import argparse

parser = argparse.ArgumentParser(description="Extract species concentration history.")
parser.add_argument("--output_file", required=True, help="Output .dat filename")
parser.add_argument("--header", required=True, help="Target header string")
args = parser.parse_args()

output_file = args.output_file
target_header = args.header

# --- Paste the rest of your existing script logic below ---
print(f"Processing '{target_header}' -> '{output_file}'")



input_file = "findmolecules.out"

#output_file = "C5H8N4O12.dat"
#target_header = "Concentration history for C5 H8 N4 O12 4(C-C) 8(H-C) 4(O-C) 12(O-N)"

#output_file = "CO2.dat"
#target_header = "Concentration history for C1 O2 2(O-C)"

#output_file = "H2O.dat"
#target_header = "Concentration history for H2 O1 2(O-H)"

found_species = False
reading_table = False

with open(input_file, "r") as infile, open(output_file, "w") as outfile:
    # '#' lines are treated as comments by xmgrace
    outfile.write("# Time (ps)    Moles/cc\n")

    for line in infile:
        stripped = line.strip()

        if not found_species:
            if stripped.startswith(target_header):
                found_species = True
            continue

        if not reading_table:
            if stripped.startswith("Time (ps)"):
                reading_table = True
            continue

        if not stripped or stripped.startswith("Concentration history"):
            break

        cols = stripped.split()
        outfile.write(f"{cols[0]:>14} {cols[1]:>14}\n")

print(f"Exported xmgrace data to {output_file}")

