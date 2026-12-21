#!/usr/bin/env python3
"""
Combine the loci recovered here with the per-locus fasta files of Li et al. (2026).

HybPiper writes <locus>.FNA with headers like ">sample extra info"; headers are cut
at the first space and each locus is written as <locus>.fasta holding the sequences
from both sources (HybPiper sequences first, upper case, as in the original script).
Published files may end in .fasta or .fa. Unlike the original script, a sample that
appears twice in one locus stops the run instead of being written twice.

python merge_loci.py --hybpiper hybpiper_sequences --published li2026_loci --out final_fasta
"""

import argparse
from pathlib import Path


def read_fasta(path):
    records, name = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                name = line[1:].split()[0]
                if name in records:
                    raise ValueError(f'Duplicate sample {name} in {path}')
                records[name] = ''
            elif name:
                records[name] += line.upper()
    return records


parser = argparse.ArgumentParser()
parser.add_argument('--hybpiper', required=True, help='folder with *.FNA from hybpiper retrieve_sequences')
parser.add_argument('--published', required=True, help='folder with <locus>.fasta from Li et al. (2026)')
parser.add_argument('--out', required=True)
args = parser.parse_args()

out = Path(args.out)
out.mkdir(parents=True, exist_ok=True)

new = {p.stem: p for p in Path(args.hybpiper).glob('*.FNA')}
old = {p.stem: p for ext in ('*.fasta', '*.fa') for p in Path(args.published).glob(ext)}

for locus in sorted(set(new) | set(old)):
    records = {}
    for source in (new, old):
        if locus in source:
            incoming = read_fasta(source[locus])
            duplicates = records.keys() & incoming.keys()
            if duplicates:
                raise ValueError(f"Duplicate samples in {locus}: {sorted(duplicates)}")
            records.update(incoming)
    with open(out / f"{locus}.fasta", 'w') as f:
        for name, seq in records.items():
            f.write(f">{name}\n{seq}\n")
