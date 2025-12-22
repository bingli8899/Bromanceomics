#!/usr/bin/env python3
"""
Concatenate CDS exons from multiple accessions by gene name.

This script processes FASTA files extracted by extract_CDS.py and organizes them
by CDS name. For each CDS, it creates a file containing sequences from all accessions
with headers formatted as >basename.

Example:
  Input files: NC081628.1_rpoA.fasta, SRR33606667_rpoA.fasta
  Output file: rpoA.fasta with sequences:
    >NC081628.1
    ATGC...
    >SRR33606667
    ATGC...
"""

import os
import sys
import argparse
from pathlib import Path
from collections import defaultdict
from Bio import SeqIO


def extract_cds_name(filename):
    """
    Extract CDS name from filename.
    
    Format: {basename}_{cds_name}.fasta
    Extract the part after the last underscore and before .fasta
    
    Examples:
        NC081628.1_rpoA.fasta -> rpoA
        SRR33606667_atpE.fasta -> atpE
        BK061352.1_rpl23.fasta -> rpl23
    
    Args:
        filename: Name of the FASTA file
        
    Returns:
        str: CDS name, or None if format is invalid
    """
    # Remove .fasta extension
    name_without_ext = filename.rsplit('.fasta', 1)[0]
    
    # Split by underscore and take the last part
    parts = name_without_ext.split('_')
    if len(parts) < 2:
        return None
    
    cds_name = parts[-1]
    return cds_name


def extract_basename(filename):
    """
    Extract basename (accession/sample ID) from filename.
    
    Format: {basename}_{cds_name}.fasta
    Extract all parts except the last one (which is CDS name)
    
    Examples:
        NC081628.1_rpoA.fasta -> NC081628.1
        SRR33606667_atpE.fasta -> SRR33606667
        BK061352.1_rpl23.fasta -> BK061352.1
    
    Args:
        filename: Name of the FASTA file
        
    Returns:
        str: Basename
    """
    # Remove .fasta extension
    name_without_ext = filename.rsplit('.fasta', 1)[0]
    
    # Split by underscore and take all but last part
    parts = name_without_ext.split('_')
    if len(parts) < 2:
        return name_without_ext
    
    basename = '_'.join(parts[:-1])
    return basename


def process_directory(input_dir, output_dir):
    """
    Process all FASTA files in input directory and concatenate by CDS name.
    
    Args:
        input_dir: Input directory containing {basename}_{cds_name}.fasta files
        output_dir: Output directory for {cds_name}.fasta files
    """
    input_path = Path(input_dir)
    output_path = Path(output_dir)
    
    # Create output directory
    output_path.mkdir(parents=True, exist_ok=True)
    
    # Find all .fasta files
    fasta_files = list(input_path.glob("*.fasta"))
    
    if not fasta_files:
        print(f"No .fasta files found in {input_dir}")
        return
    
    print(f"Found {len(fasta_files)} FASTA files")
    print()
    
    # Organize sequences by CDS name
    cds_sequences = defaultdict(list)  # {cds_name: [(basename, sequence), ...]}
    cds_file_count = defaultdict(int)  # {cds_name: count}
    
    # Process each file
    for fasta_file in sorted(fasta_files):
        cds_name = extract_cds_name(fasta_file.name)
        basename = extract_basename(fasta_file.name)
        
        if cds_name is None:
            print(f"WARNING: Could not extract CDS name from {fasta_file.name}")
            continue
        
        # Read sequence
        try:
            record = SeqIO.read(fasta_file, "fasta")
            sequence = record.seq
            
            # Store the sequence with its basename
            cds_sequences[cds_name].append((basename, sequence))
            cds_file_count[cds_name] += 1
            
        except Exception as e:
            print(f"ERROR: Could not read {fasta_file.name}: {e}")
            continue
    
    print(f"Found {len(cds_sequences)} unique CDS names")
    print()
    
    # Write output files
    print("Writing output files:")
    print()
    
    for cds_name in sorted(cds_sequences.keys()):
        output_file = output_path / f"{cds_name}.fasta"
        
        # Write sequences to output file
        with open(output_file, 'w') as f:
            for basename, sequence in cds_sequences[cds_name]:
                # Write header with basename only
                f.write(f">{basename}\n")
                # Write sequence in lines of 60 characters
                seq_str = str(sequence)
                for i in range(0, len(seq_str), 60):
                    f.write(seq_str[i:i+60] + '\n')
        
        num_sequences = len(cds_sequences[cds_name])
        total_length = sum(len(seq) for _, seq in cds_sequences[cds_name])
        
        print(f"  {cds_name}.fasta: {num_sequences} sequences, {total_length:,} total bp")
    
    print()
    print("=" * 80)
    print("Summary:")
    print(f"  Total CDS names: {len(cds_sequences)}")
    print(f"  Total input files processed: {sum(cds_file_count.values())}")
    print(f"  Output files created: {len(cds_sequences)}")
    print("=" * 80)


def main():
    parser = argparse.ArgumentParser(
        description='Concatenate CDS exons by gene name from multiple accessions',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Process extracted CDS exons
  python concatenate_cds_exons.py -i plastome_exons -o cds_concatenated
  
  # The output will have one file per CDS:
  # cds_concatenated/rpoA.fasta
  # cds_concatenated/atpE.fasta
  # cds_concatenated/rpl23.fasta
  # etc.
  
  # Each output file contains sequences from all accessions:
  # >NC081628.1
  # ATGC...
  # >SRR33606667
  # ATGC...
        """
    )
    
    parser.add_argument('-i', '--input', required=True,
                        help='Input directory containing {basename}_{cds_name}.fasta files')
    parser.add_argument('-o', '--output', required=True,
                        help='Output directory for {cds_name}.fasta files')
    
    args = parser.parse_args()
    
    # Process directory
    process_directory(args.input, args.output)
    
    print("Done!")


if __name__ == "__main__":
    main()
