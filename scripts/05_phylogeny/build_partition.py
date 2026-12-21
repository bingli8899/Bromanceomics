#!/usr/bin/env python3
"""
Build the exon / spacer partition file for the plastome alignment.

The GenBank annotation of a reference that is in the alignment (NC_080307) is
projected onto the alignment columns. Exons = CDS, rRNA and tRNA; everything else
(introns and intergenic regions) is spacer. Columns where the reference has a gap
take the label of their neighbours if both sides agree, otherwise spacer.

python build_partition.py --alignment data/alignments/plastome_557taxa_accessions.fasta \
    --ref_name NC080307 --genbank data/reference/NC_080307.1.gb \
    --ref_no_ir2 data/reference/NC080307.1_removed_IR2.fasta --out partitions_exon_spacer.txt
"""

import argparse
import numpy as np
from Bio import SeqIO

EXON_TYPES = {"CDS", "rRNA", "tRNA"}


def exon_mask(genbank, length):
    """True for every reference base inside an exon, up to `length` (IR2 removed)."""
    record = SeqIO.read(genbank, "genbank")
    mask = np.zeros(len(record.seq), dtype=bool)
    for feature in record.features:
        if feature.type in EXON_TYPES:
            for part in feature.location.parts:
                mask[int(part.start):int(part.end)] = True
    return str(record.seq).upper()[:length], mask[:length]


def label_columns(row, ref, mask):
    """1 = exon, 0 = spacer for every alignment column."""
    label = np.full(len(row), -1, dtype=np.int8)
    i = 0
    for col, base in enumerate(row.upper()):
        if base in "-.":
            continue
        # trimming removed some reference bases, so walk forward to the next match
        while ref[i] != base:
            i += 1
        label[col] = mask[i]
        i += 1

    # reference-gap columns
    col = 0
    while col < len(label):
        if label[col] != -1:
            col += 1
            continue
        end = col
        while end < len(label) and label[end] == -1:
            end += 1
        left = label[col - 1] if col > 0 else -1
        right = label[end] if end < len(label) else -1
        label[col:end] = left if (left == right and left != -1) else 0
        col = end
    return label


def ranges(label, value):
    """1-based inclusive blocks of columns with this label, RAxML style."""
    out, col = [], 0
    while col < len(label):
        if label[col] != value:
            col += 1
            continue
        end = col
        while end < len(label) and label[end] == value:
            end += 1
        out.append(f"{col + 1}-{end}" if end > col + 1 else f"{col + 1}")
        col = end
    return " ".join(out)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--alignment", required=True)
    parser.add_argument("--ref_name", required=True, help="header of the reference in the alignment")
    parser.add_argument("--genbank", required=True, help="GenBank file of the reference")
    parser.add_argument("--ref_no_ir2", required=True, help="reference fasta after IR2 removal")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    no_ir2 = str(SeqIO.read(args.ref_no_ir2, "fasta").seq).upper()
    ref, mask = exon_mask(args.genbank, len(no_ir2))
    assert ref == no_ir2, "IR2-removed reference is not a prefix of the GenBank sequence"

    row = None
    for record in SeqIO.parse(args.alignment, "fasta"):
        if record.id == args.ref_name:
            row = str(record.seq)
    if row is None:
        raise SystemExit(f"{args.ref_name} not in alignment")

    label = label_columns(row, ref, mask)
    with open(args.out, "w") as f:
        f.write(f"DNA, exons = {ranges(label, 1)}\n")
        f.write(f"DNA, spacers = {ranges(label, 0)}\n")
    print(f"exons: {(label == 1).sum()} columns, spacers: {(label == 0).sum()} columns")


if __name__ == "__main__":
    main()
