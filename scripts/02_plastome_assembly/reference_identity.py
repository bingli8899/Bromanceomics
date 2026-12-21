#!/usr/bin/env python3
"""
Percent identity between every sequence in an alignment and the mapping reference.

Used to flag reference-biased assemblies, i.e. consensus sequences that are nearly
identical to the reference because too few reads carried the sample's own variants.
Only columns where both sequences have A/C/G/T are compared.

python reference_identity.py alignment.fasta NC062148 > reference_identity.txt
"""

import sys
from Bio import AlignIO

aln_path, ref_id = sys.argv[1], sys.argv[2]
aln = AlignIO.read(aln_path, "fasta")

ref_seq = None
for record in aln:
    if record.id.split(".")[0] == ref_id:
        ref_seq = str(record.seq).upper()
        break
if ref_seq is None:
    sys.exit(f"{ref_id} not found in {aln_path}")

VALID = set("ACGT")
print("taxon\tpercent_identity\tcompared_sites\tmismatches")
for record in aln:
    seq = str(record.seq).upper()
    compared = mismatches = 0
    for a, b in zip(ref_seq, seq):
        if a in VALID and b in VALID:
            compared += 1
            if a != b:
                mismatches += 1
    identity = 100 * (compared - mismatches) / compared if compared else float("nan")
    print(f"{record.id}\t{identity:.6f}\t{compared}\t{mismatches}")
