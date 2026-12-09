#!/usr/bin/env python3
import sys
import os
import argparse

################################################################################
# keep_protein_membrane_only.py
# Removes ions and waters.
# Keeps protein + membrane in the output PDB (no shifting).
################################################################################

# Filter unwanted residues
ion_resnames = {"Na+", "Cl-", "K+", "CA", "MG"}
water_resnames = {"HOH","WAT","SOL","TIP3"}

def keep_protein_membrane(input_file, output_file, verbose=True):
    kept_atoms = 0
    removed_atoms = 0

    with open(output_file, 'w') as fout, open(input_file, 'r') as fin:
        for line in fin:
            if line.startswith(('ATOM','HETATM')):
                resname = line[17:20].strip()

                # skip ions and water
                if resname in ion_resnames or resname in water_resnames:
                    removed_atoms += 1
                    continue

                fout.write(line)
                kept_atoms += 1
            else:
                fout.write(line)

    if verbose:
        print(f"Writing {output_file} (protein + membrane only)")
        print(f"Kept atoms: {kept_atoms}, Removed atoms: {removed_atoms}")

################################################################################
# Main
################################################################################
parser = argparse.ArgumentParser(description='Remove ions & waters, keep protein + membrane (no shifting)')
parser.add_argument("-i", type=str, help="Input PDB (protein+membrane+ions+water)", required=True)
parser.add_argument("-o", type=str, help="Output PDB file", required=True)
args = parser.parse_args()

if not os.path.isfile(args.i):
    print("Error: input file does not exist")
    sys.exit()

keep_protein_membrane(args.i, args.o)

