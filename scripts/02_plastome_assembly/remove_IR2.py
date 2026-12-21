#!/usr/bin/env python3
"""
Remove the second inverted repeat (IR2) from plastome fasta files.

The coordinate table is tab-delimited: Filename (without .fasta), start, end (1-based).
Files not listed in the table are copied unchanged.
"""

import argparse
import os
import shutil
from pathlib import Path


def read_coordinates(txt_file):
    regions = {}
    with open(txt_file) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 3 and parts[0] != 'Filename':
                regions[parts[0] + '.fasta'] = (int(parts[1]) - 1, int(parts[2]))
    return regions


def remove_ir2(input_folder, txt_file, output_folder):
    os.makedirs(output_folder, exist_ok=True)
    regions = read_coordinates(txt_file)

    for fasta_file in sorted(Path(input_folder).glob('*.fasta')):
        if fasta_file.name not in regions:
            shutil.copy2(fasta_file, Path(output_folder) / fasta_file.name)
            continue

        start, end = regions[fasta_file.name]
        with open(fasta_file) as f:
            lines = f.readlines()
        header = lines[0]
        sequence = ''.join(line.strip() for line in lines[1:])
        sequence = sequence[:start] + sequence[end:]

        with open(Path(output_folder) / f"{fasta_file.stem}_removed_IR2.fasta", 'w') as f:
            f.write(header)
            for i in range(0, len(sequence), 80):
                f.write(sequence[i:i+80] + '\n')
        print(f"{fasta_file.name}: removed {end - start} bp")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Remove IR2 from plastome fasta files')
    parser.add_argument('--input_folder', required=True)
    parser.add_argument('--txt_file', required=True, help='IR2 coordinates')
    parser.add_argument('--output_folder', required=True)
    args = parser.parse_args()
    remove_ir2(args.input_folder, args.txt_file, args.output_folder)
