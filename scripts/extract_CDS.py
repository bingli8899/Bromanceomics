#!/usr/bin/env python3
"""
Extract CDS regions from GenBank (.gbf) and FASTA (.fsa) files.

This script reads GenBank annotation files and corresponding FASTA files,
extracts CDS regions (handling complement and join operations), and saves
each CDS as a separate FASTA file named as {basename}_{gene_name}.fasta

usage example: 
python extract_CDS.py \
  --input plann_annotated_output \
  --output cds_extracted 
"""

import os
import sys
import re
import argparse
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq


def extract_cds_sequence(feature, genome_sequence):
    """
    Extract CDS sequence from genome without applying reverse complement.
    Simply extracts and concatenates the genomic regions.
    
    Args:
        feature: BioPython SeqFeature object
        genome_sequence: Full genome sequence (Bio.Seq object or string)
        
    Returns:
        Bio.Seq: Extracted CDS sequence (without reverse complement)
    """
    if isinstance(genome_sequence, str):
        genome_sequence = Seq(genome_sequence)
    
    # Extract coordinates without applying complement
    segments = []
    
    # Check if it's a compound location (join)
    if hasattr(feature.location, 'parts'):
        # Multiple parts (join) - extract each part
        for part in feature.location.parts:
            segments.append(genome_sequence[int(part.start):int(part.end)])
    else:
        # Single region
        segments.append(genome_sequence[int(feature.location.start):int(feature.location.end)])
    
    # Concatenate all segments
    return Seq('').join(segments)


def extract_cds_from_genbank(gbf_file, fsa_file, output_dir):
    """
    Extract all CDS regions from a GenBank file and save as individual FASTA files.
    
    Args:
        gbf_file: Path to GenBank file
        fsa_file: Path to corresponding FASTA file
        output_dir: Directory to save output FASTA files
    """
    # Get basename from gbf file
    basename = Path(gbf_file).stem
    if basename.endswith('_plann_annotated'):
        basename = basename.replace('_plann_annotated', '')
    
    print(f"Processing {basename}...")
    
    # Read the genome sequence from FASTA file
    try:
        fasta_record = SeqIO.read(fsa_file, "fasta")
        genome_seq = fasta_record.seq
        print(f"  Loaded genome sequence: {len(genome_seq)} bp")
    except Exception as e:
        print(f"  ERROR: Could not read FASTA file {fsa_file}: {e}")
        return
    
    # Parse GenBank file
    try:
        gb_record = SeqIO.read(gbf_file, "genbank")
    except Exception as e:
        print(f"  ERROR: Could not read GenBank file {gbf_file}: {e}")
        return
    
    # Extract CDS features
    cds_count = 0
    total_cds_length = 0
    for feature in gb_record.features:
        if feature.type == "CDS":
            # Get gene name
            gene_name = feature.qualifiers.get('gene', ['unknown'])[0]
            
            # Extract sequence using BioPython's built-in method
            try:
                cds_seq = extract_cds_sequence(feature, genome_seq)
                
                # Create output filename
                output_file = output_dir / f"{basename}_{gene_name}.fasta"
                
                # Write to file
                with open(output_file, 'w') as f:
                    f.write(f">{basename}_{gene_name}\n")
                    # Write sequence in lines of 60 characters
                    seq_str = str(cds_seq)
                    for i in range(0, len(seq_str), 60):
                        f.write(seq_str[i:i+60] + '\n')
                
                cds_count += 1
                total_cds_length += len(cds_seq)
                print(f"  Extracted {gene_name}: {len(cds_seq)} bp -> {output_file.name}")
                
            except Exception as e:
                print(f"  WARNING: Could not extract CDS for {gene_name}: {e}")
                continue
    
    print(f"  Total CDS extracted: {cds_count}")
    print(f"  Total CDS length: {total_cds_length:,} bp")


def process_directory(input_dir, output_dir):
    """
    Process all .gbf and .fsa file pairs in a directory.
    
    Args:
        input_dir: Input directory containing .gbf and .fsa files
        output_dir: Output directory for extracted CDS FASTA files
    """
    input_path = Path(input_dir)
    output_path = Path(output_dir)
    
    # Create output directory if it doesn't exist
    output_path.mkdir(parents=True, exist_ok=True)
    
    # Find all .gbf files
    gbf_files = list(input_path.glob("*.gbf"))
    
    if not gbf_files:
        print(f"No .gbf files found in {input_dir}")
        return
    
    print(f"Found {len(gbf_files)} GenBank files")
    
    # Process each .gbf file
    for gbf_file in sorted(gbf_files):
        # Find corresponding .fsa file
        fsa_file = gbf_file.with_suffix('.fsa')
        
        if not fsa_file.exists():
            print(f"WARNING: No corresponding .fsa file for {gbf_file.name}")
            continue
        
        # Extract CDS
        extract_cds_from_genbank(gbf_file, fsa_file, output_path)
        print()


def main():
    parser = argparse.ArgumentParser(
        description='Extract CDS regions from GenBank and FASTA files',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
    Examples:
    # Process files in test directory
    python extract_CDS.py -i test -o test/cds_output
    
    # Process files in plann_annotated_output directory
    python extract_CDS.py -i plann_annotated_output -o cds_extracted
            """
        )
    
    parser.add_argument('-i', '--input', required=True,
                        help='Input directory containing .gbf and .fsa files')
    parser.add_argument('-o', '--output', required=True,
                        help='Output directory for extracted CDS FASTA files')
    
    args = parser.parse_args()
    
    # Process the directory
    process_directory(args.input, args.output)
    
    print("Done!")


if __name__ == "__main__":
    main()
