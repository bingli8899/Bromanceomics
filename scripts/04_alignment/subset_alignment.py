#!/usr/bin/env python3
"""
Subset the plastome alignment to the final taxon set and relabel by species.

The accession table (data/accessions/plastome_accessions.tsv) lists the one accession
kept per species. Writes two copies of the alignment: one with species names as
headers (used for the trees) and one with accessions.

python subset_alignment.py -i trimmed_alignment.fasta -t data/accessions/plastome_accessions.tsv -o data/alignments/plastome_557taxa
"""

import argparse
import csv
from Bio import SeqIO

parser = argparse.ArgumentParser()
parser.add_argument('-i', '--input', required=True)
parser.add_argument('-t', '--table', required=True)
parser.add_argument('-o', '--out_prefix', required=True)
args = parser.parse_args()

species = {}
with open(args.table) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        species[row['accession']] = row['species']

found = 0
with open(args.out_prefix + '.fasta', 'w') as by_species, \
     open(args.out_prefix + '_accessions.fasta', 'w') as by_accession:
    for record in SeqIO.parse(args.input, 'fasta'):
        acc = record.id.split('.')[0]
        if acc in species:
            by_species.write(f">{species[acc]}\n{record.seq}\n")
            by_accession.write(f">{acc}\n{record.seq}\n")
            found += 1

print(f"{found} of {len(species)} accessions written")
