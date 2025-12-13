#!/usr/bin/env python3
"""
Script to revise HybPiper retrieved sequences.
- Converts *.FNA files to *.fasta files
- Removes text after the first space in sequence headers
"""

import argparse
import os
from pathlib import Path


def process_fna_file(input_file, output_file):
    """
    Process a single FNA file and write to FASTA output.
    
    Args:
        input_file: Path to input FNA file
        output_file: Path to output FASTA file
    """
    with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
        for line in infile:
            line = line.rstrip('\n')
            
            # If line is a header (starts with '>'), keep only the first word
            if line.startswith('>'):
                header = line.split()[0]
                outfile.write(header + '\n')
            else:
                # Write sequence lines as-is
                outfile.write(line + '\n')


def main():
    parser = argparse.ArgumentParser(
        description='Convert HybPiper FNA files to FASTA format with cleaned headers'
    )
    parser.add_argument(
        '--input_dir',
        type=str,
        required=True,
        help='Directory containing input *.FNA files'
    )
    parser.add_argument(
        '--output_dir',
        type=str,
        required=True,
        help='Directory to save output *.fasta files'
    )
    
    args = parser.parse_args()
    
    # Create output directory if it doesn't exist
    output_path = Path(args.output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    # Find all FNA files in input directory
    input_path = Path(args.input_dir)
    fna_files = list(input_path.glob('*.FNA'))
    
    if not fna_files:
        print(f"No *.FNA files found in {args.input_dir}")
        return
    
    # Process each FNA file
    for fna_file in fna_files:
        # Create output filename by replacing extension
        output_filename = fna_file.stem + '.fasta'
        output_file = output_path / output_filename
        
        try:
            process_fna_file(fna_file, output_file)
            print(f"✓ Processed: {fna_file.name} → {output_file.name}")
        except Exception as e:
            print(f"✗ Error processing {fna_file.name}: {e}")
    
    print(f"\nCompleted! Processed {len(fna_files)} files.")


if __name__ == '__main__':
    main()
