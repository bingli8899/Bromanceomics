#!/usr/bin/env python3
"""
Remove inverted repeat 2 (IR2) regions from FASTA files.
Files not in txt_file are copied directly to output folder.
"""

import argparse
import os
import shutil
from pathlib import Path

def parse_ir2_info(txt_file):
    """Parse txt file and return dict: {filename: (start, end)}"""
    ir2_regions = {}
    with open(txt_file, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 3 and parts[0] != 'Filename':
                fasta_name = parts[0] + '.fasta'
                start, end = int(parts[1]), int(parts[2])
                ir2_regions[fasta_name] = (start - 1, end)  # Convert to 0-based start
    return ir2_regions

def remove_ir2(input_folder, txt_file, output_folder):
    """Remove IR2 regions from FASTA files or copy if not in txt_file"""
    os.makedirs(output_folder, exist_ok=True)
    ir2_regions = parse_ir2_info(txt_file)
    
    for fasta_file in sorted(Path(input_folder).glob('*.fasta')):
        if fasta_file.name not in ir2_regions:
            # Copy file directly to output folder
            output_file = Path(output_folder) / fasta_file.name
            shutil.copy2(fasta_file, output_file)
            print(f"Copied: {fasta_file.name} (not in txt_file)")
            continue
        
        start, end = ir2_regions[fasta_file.name]
        
        # Read FASTA
        with open(fasta_file, 'r') as f:
            lines = f.readlines()
        
        # Extract header and sequence
        header = lines[0]
        sequence = ''.join(line.strip() for line in lines[1:])
        
        # Remove IR2 region
        new_sequence = sequence[:start] + sequence[end:]
        
        # Write output
        output_file = Path(output_folder) / f"{fasta_file.stem}_removed_IR2.fasta"
        with open(output_file, 'w') as f:
            f.write(header)
            # Write sequence in 80-char lines
            for i in range(0, len(new_sequence), 80):
                f.write(new_sequence[i:i+80] + '\n')
        
        print(f"Processed: {fasta_file.name} (removed {end-start} bp)")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Remove IR2 regions from FASTA files')
    parser.add_argument('--input_folder', required=True, help='Folder with FASTA files')
    parser.add_argument('--txt_file', required=True, help='Text file with IR2 coordinates')
    parser.add_argument('--output_folder', required=True, help='Output folder for processed files')
    
    args = parser.parse_args()
    remove_ir2(args.input_folder, args.txt_file, args.output_folder)
