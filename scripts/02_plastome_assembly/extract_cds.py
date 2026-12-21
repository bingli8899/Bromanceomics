#!/usr/bin/env python3
"""
Extract CDS sequences from plann annotations and pool them by gene.

For every <sample>_plann_annotated.gbf/.fsa pair in the input folder, the exons of
each CDS are joined in genome order (strand is fixed later by mafft
--adjustdirectionaccurately). One fasta per gene is written to the output folder,
with the sample name as the sequence header.

python extract_cds.py -i plann_annotated_output -o plastid_cds
"""

import argparse
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq


def cds_sequence(feature, genome):
    parts = [genome[int(p.start):int(p.end)] for p in feature.location.parts]
    return Seq('').join(parts)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', required=True, help='folder with .gbf and .fsa files')
    parser.add_argument('-o', '--output', required=True)
    args = parser.parse_args()

    genes = defaultdict(list)
    for gbf in sorted(Path(args.input).glob('*.gbf')):
        fsa = gbf.with_suffix('.fsa')
        if not fsa.exists():
            print(f"no .fsa for {gbf.name}, skipped")
            continue
        sample = gbf.stem.replace('_plann_annotated', '')
        genome = SeqIO.read(fsa, 'fasta').seq
        sample_genes = {}
        for feature in SeqIO.read(gbf, 'genbank').features:
            if feature.type == 'CDS':
                gene = feature.qualifiers.get('gene', ['unknown'])[0]
                # Match the original per-sample output when a gene has two IR copies.
                sample_genes[gene] = cds_sequence(feature, genome)
        for gene, seq in sample_genes.items():
            genes[gene].append((sample, seq))

    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    for gene, records in sorted(genes.items()):
        with open(out / f"{gene}.fasta", 'w') as f:
            for sample, seq in records:
                f.write(f">{sample}\n{seq}\n")
        print(f"{gene}: {len(records)} sequences")


if __name__ == '__main__':
    main()
