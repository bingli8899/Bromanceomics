#!/usr/bin/env python3
"""
Summary statistics of an alignment: number of taxa and columns, variable and
parsimony-informative sites, GC content and missing data.

python alignment_stats.py alignment.fasta
"""

import sys
import numpy as np
from Bio import SeqIO

records = list(SeqIO.parse(sys.argv[1], 'fasta'))
M = np.array([np.frombuffer(str(r.seq).upper().encode(), dtype=np.uint8) for r in records])
ntax, ncol = M.shape

counts = np.array([(M == ord(b)).sum(axis=0) for b in 'ACGT'])   # 4 x ncol
variable = (counts > 0).sum(axis=0) >= 2
informative = (counts >= 2).sum(axis=0) >= 2
bases = counts.sum()
gc = counts[1].sum() + counts[2].sum()

print(f"taxa\t{ntax}")
print(f"columns\t{ncol}")
print(f"variable sites\t{variable.sum()} ({100 * variable.mean():.1f}%)")
print(f"parsimony-informative sites\t{informative.sum()} ({100 * informative.mean():.1f}%)")
print(f"GC content\t{100 * gc / bases:.1f}%")
print(f"missing data\t{100 * (1 - bases / (ntax * ncol)):.1f}%")
