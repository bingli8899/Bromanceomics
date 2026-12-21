#!/usr/bin/env python3
"""
Drop sequences with too much missing data from an alignment.

Missing = every character that is not A, C, G or T (gaps, N, ? and ambiguity
codes), as in the per-sequence faCount table used for the original filter.
Sequences above --max_missing are removed, together with any accession listed in
--exclude (one per line), e.g. the reference-biased assemblies found with
reference_identity.py. Version suffixes (".1") are ignored when matching
accessions. A per-sequence table is written next to the output.

python filter_alignment.py -i trimmed.fasta -o filtered.fasta --max_missing 0.5 --exclude drop.txt
"""

import argparse
import re
from Bio import SeqIO

parser = argparse.ArgumentParser()
parser.add_argument('-i', '--input', required=True)
parser.add_argument('-o', '--output', required=True)
parser.add_argument('--max_missing', type=float, default=0.5)
parser.add_argument('--exclude', help='file with accessions to drop')
args = parser.parse_args()

exclude = set()
if args.exclude:
    exclude = {re.sub(r'\.\d+$', '', line.strip()) for line in open(args.exclude) if line.strip()}

kept = []
with open(args.output + '.missing.tsv', 'w') as table:
    table.write('accession\tmissing_rate\tkept\n')
    for record in SeqIO.parse(args.input, 'fasta'):
        seq = str(record.seq).upper()
        missing = 1 - sum(seq.count(c) for c in 'ACGT') / len(seq)
        keep = missing <= args.max_missing and re.sub(r'\.\d+$', '', record.id) not in exclude
        table.write(f"{record.id}\t{missing:.4f}\t{keep}\n")
        if keep:
            kept.append(record)

SeqIO.write(kept, args.output, 'fasta')
print(f"kept {len(kept)} sequences")
