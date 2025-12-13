#!/usr/bin/env python3
"""
Script to merge FASTA files from two directories based on matching basenames.

Usage: python merge_fasta_sequences.py --input_dir1 <dir1> --input_dir2 <dir2> --output_dir <output_dir>

This script:
1. Identifies FASTA files with matching basenames in both directories
2. Merges sequences from matched files (concatenates sequences, keeps first header)
3. Copies files that exist in only one directory to the output directory
4. Handles files with special suffixes (e.g., Aco000385.fasta and Aco000385Brored.fasta)
5. Generates a detailed report of the merge operation

Strategy for matching:
- Primary basename: "Aco000037" (without any special suffix)
- Exact matches: Both directories have "Aco000037.fasta"
- Suffix variants: One has "Aco000037.fasta" and the other has "Aco000037Brored.fasta"
  (same primary basename but different breed/variant designation)
- Unique files: File exists in only one directory

Output:
- Merged sequences are written to output directory
- A summary report is created (merge_summary.txt)
"""

import sys
import os
import re
import argparse
import shutil
from pathlib import Path
from collections import defaultdict


def extract_primary_basename(filename):
    """
    Extract the primary basename from a FASTA filename.
    
    Examples:
        "Aco000037.fasta" -> "Aco000037"
        "Aco000385Brored.fasta" -> "Aco000385"
        "Aco001742Broacu.fasta" -> "Aco001742"
    
    Args:
        filename (str): FASTA filename
        
    Returns:
        str: Primary basename without special suffix or extension
    """
    # Remove .fasta extension
    name_without_ext = filename.replace('.fasta', '').replace('.fa', '')
    
    # Extract primary accession (pattern: Aco followed by digits)
    # This handles cases like "Aco000037" or "Aco000385Brored"
    match = re.match(r'(Aco\d+)', name_without_ext)
    if match:
        return match.group(1)
    
    return name_without_ext


def get_suffix(filename):
    """
    Extract the suffix from a filename (e.g., "Brored", "Broacu", "Bropan", or empty string).
    
    Examples:
        "Aco000037.fasta" -> ""
        "Aco000385Brored.fasta" -> "Brored"
        "Aco001742Broacu.fasta" -> "Broacu"
    
    Args:
        filename (str): FASTA filename
        
    Returns:
        str: Suffix after the primary basename, or empty string if none
    """
    name_without_ext = filename.replace('.fasta', '').replace('.fa', '')
    primary = extract_primary_basename(filename)
    
    suffix = name_without_ext[len(primary):]
    return suffix


def read_fasta(filepath):
    """
    Read a multi-sequence FASTA file and return all sequences.
    
    Args:
        filepath (str): Path to FASTA file
        
    Returns:
        list: List of tuples (header, sequence) where header includes '>' and sequence is uppercase
    """
    try:
        sequences = []
        current_header = None
        current_seq = []
        
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    # Save previous sequence if exists
                    if current_header is not None:
                        sequences.append((current_header, ''.join(current_seq).upper()))
                    # Start new sequence
                    current_header = line
                    current_seq = []
                else:
                    current_seq.append(line)
            
            # Save last sequence
            if current_header is not None:
                sequences.append((current_header, ''.join(current_seq).upper()))
        
        return sequences
        
    except Exception as e:
        print(f"Error reading {filepath}: {e}")
        return None


def write_fasta(filepath, sequences, line_width=80):
    """
    Write a multi-sequence FASTA file with formatted sequences.
    
    Args:
        filepath (str): Output file path
        sequences (list): List of tuples (header, sequence)
        line_width (int): Characters per line in sequence (default: 80)
        
    Returns:
        bool: True if successful, False otherwise
    """
    try:
        with open(filepath, 'w') as f:
            for header, sequence in sequences:
                f.write(header + '\n')
                # Write sequence with line wrapping
                for i in range(0, len(sequence), line_width):
                    f.write(sequence[i:i+line_width] + '\n')
        
        return True
        
    except Exception as e:
        print(f"Error writing {filepath}: {e}")
        return False


def merge_fasta_sequences(filepath1, filepath2, output_filepath):
    """
    Merge two multi-sequence FASTA files by combining all sequences.
    
    Args:
        filepath1 (str): Path to first FASTA file
        filepath2 (str): Path to second FASTA file
        output_filepath (str): Path to output merged file
        
    Returns:
        dict: Statistics including source files and sequence counts
    """
    # Read both files
    sequences1 = read_fasta(filepath1)
    sequences2 = read_fasta(filepath2)
    
    if sequences1 is None or sequences2 is None:
        return None
    
    # Combine all sequences
    all_sequences = sequences1 + sequences2
    
    # Calculate total bases
    total_bases1 = sum(len(seq) for _, seq in sequences1)
    total_bases2 = sum(len(seq) for _, seq in sequences2)
    total_merged = sum(len(seq) for _, seq in all_sequences)
    
    # Write merged file
    success = write_fasta(output_filepath, all_sequences)
    
    if success:
        return {
            'file1': os.path.basename(filepath1),
            'file1_seqs': len(sequences1),
            'file1_len': total_bases1,
            'file2': os.path.basename(filepath2),
            'file2_seqs': len(sequences2),
            'file2_len': total_bases2,
            'merged_seqs': len(all_sequences),
            'merged_len': total_merged,
        }
    
    return None


def copy_fasta(input_filepath, output_filepath):
    """
    Copy a FASTA file to output directory.
    
    Args:
        input_filepath (str): Path to input file
        output_filepath (str): Path to output file
        
    Returns:
        dict: Statistics about the copied file
    """
    try:
        shutil.copy2(input_filepath, output_filepath)
        
        # Get file statistics
        sequences = read_fasta(input_filepath)
        if sequences:
            total_bases = sum(len(seq) for _, seq in sequences)
            return {
                'file': os.path.basename(input_filepath),
                'seqs': len(sequences),
                'seq_len': total_bases,
            }
        
        return None
        
    except Exception as e:
        print(f"Error copying {input_filepath}: {e}")
        return None


def organize_files_by_basename(input_dir):
    """
    Organize FASTA files by primary basename.
    
    Args:
        input_dir (str): Input directory path
        
    Returns:
        dict: Dictionary mapping primary basename to list of full filenames
    """
    basename_map = defaultdict(list)
    
    try:
        for filename in os.listdir(input_dir):
            if filename.endswith('.fasta') or filename.endswith('.fa'):
                primary = extract_primary_basename(filename)
                basename_map[primary].append(filename)
    
    except Exception as e:
        print(f"Error scanning directory {input_dir}: {e}")
    
    return basename_map


def process_merge(input_dir1, input_dir2, output_dir):
    """
    Main function to process and merge FASTA files from two directories.
    
    Args:
        input_dir1 (str): First input directory
        input_dir2 (str): Second input directory
        output_dir (str): Output directory
        
    Returns:
        dict: Summary statistics of the merge operation
    """
    # Validate input directories
    if not os.path.isdir(input_dir1):
        print(f"Error: Input directory 1 does not exist: {input_dir1}")
        return None
    
    if not os.path.isdir(input_dir2):
        print(f"Error: Input directory 2 does not exist: {input_dir2}")
        return None
    
    # Create output directory
    try:
        Path(output_dir).mkdir(parents=True, exist_ok=True)
    except Exception as e:
        print(f"Error creating output directory: {e}")
        return None
    
    # Organize files by primary basename
    print(f"Scanning directories...")
    files_dir1 = organize_files_by_basename(input_dir1)
    files_dir2 = organize_files_by_basename(input_dir2)
    
    # Collect all unique basenames
    all_basenames = set(files_dir1.keys()) | set(files_dir2.keys())
    
    print(f"Found {len(all_basenames)} unique basenames to process")
    
    # Statistics
    stats = {
        'merged': [],
        'unique_dir1': [],
        'unique_dir2': [],
        'errors': [],
    }
    
    print("Processing files...")
    
    for primary_basename in sorted(all_basenames):
        files_in_dir1 = files_dir1.get(primary_basename, [])
        files_in_dir2 = files_dir2.get(primary_basename, [])
        
        if files_in_dir1 and files_in_dir2:
            # Both directories have this basename
            # Try to find exact match first, then handle variants
            
            exact_match_dir1 = None
            exact_match_dir2 = None
            
            # Look for exact match (no suffix)
            for fname in files_in_dir1:
                if get_suffix(fname) == '':
                    exact_match_dir1 = fname
                    break
            
            for fname in files_in_dir2:
                if get_suffix(fname) == '':
                    exact_match_dir2 = fname
                    break
            
            # If both have exact matches, merge them
            if exact_match_dir1 and exact_match_dir2:
                filepath1 = os.path.join(input_dir1, exact_match_dir1)
                filepath2 = os.path.join(input_dir2, exact_match_dir2)
                output_filepath = os.path.join(output_dir, exact_match_dir1)
                
                merge_result = merge_fasta_sequences(filepath1, filepath2, output_filepath)
                
                if merge_result:
                    stats['merged'].append(merge_result)
                else:
                    error_msg = f"Failed to merge {primary_basename}"
                    stats['errors'].append(error_msg)
                
                # Handle remaining variants (if any)
                remaining_dir1 = [f for f in files_in_dir1 if f != exact_match_dir1]
                remaining_dir2 = [f for f in files_in_dir2 if f != exact_match_dir2]
                
                for fname in remaining_dir1:
                    filepath = os.path.join(input_dir1, fname)
                    output_filepath = os.path.join(output_dir, fname)
                    copy_result = copy_fasta(filepath, output_filepath)
                    if copy_result:
                        stats['unique_dir1'].append(copy_result)
                
                for fname in remaining_dir2:
                    filepath = os.path.join(input_dir2, fname)
                    output_filepath = os.path.join(output_dir, fname)
                    copy_result = copy_fasta(filepath, output_filepath)
                    if copy_result:
                        stats['unique_dir2'].append(copy_result)
            
            else:
                # At least one doesn't have exact match - copy all files from both directories
                for fname in files_in_dir1:
                    filepath = os.path.join(input_dir1, fname)
                    output_filepath = os.path.join(output_dir, fname)
                    copy_result = copy_fasta(filepath, output_filepath)
                    if copy_result:
                        stats['unique_dir1'].append(copy_result)
                
                for fname in files_in_dir2:
                    filepath = os.path.join(input_dir2, fname)
                    output_filepath = os.path.join(output_dir, fname)
                    copy_result = copy_fasta(filepath, output_filepath)
                    if copy_result:
                        stats['unique_dir2'].append(copy_result)
        
        elif files_in_dir1:
            # Only in directory 1
            for fname in files_in_dir1:
                filepath = os.path.join(input_dir1, fname)
                output_filepath = os.path.join(output_dir, fname)
                copy_result = copy_fasta(filepath, output_filepath)
                if copy_result:
                    stats['unique_dir1'].append(copy_result)
        
        else:
            # Only in directory 2
            for fname in files_in_dir2:
                filepath = os.path.join(input_dir2, fname)
                output_filepath = os.path.join(output_dir, fname)
                copy_result = copy_fasta(filepath, output_filepath)
                if copy_result:
                    stats['unique_dir2'].append(copy_result)
    
    return stats


def write_summary_report(output_dir, stats, input_dir1, input_dir2):
    """
    Write a detailed summary report of the merge operation.
    
    Args:
        output_dir (str): Output directory
        stats (dict): Statistics from merge operation
        input_dir1 (str): First input directory path
        input_dir2 (str): Second input directory path
    """
    report_path = os.path.join(output_dir, 'merge_summary.txt')
    
    try:
        with open(report_path, 'w') as f:
            f.write("=" * 80 + "\n")
            f.write("FASTA MERGE SUMMARY REPORT\n")
            f.write("=" * 80 + "\n\n")
            
            f.write("DIRECTORIES\n")
            f.write("-" * 80 + "\n")
            f.write(f"Input Directory 1: {input_dir1}\n")
            f.write(f"Input Directory 2: {input_dir2}\n")
            f.write(f"Output Directory:  {output_dir}\n\n")
            
            f.write("STATISTICS\n")
            f.write("-" * 80 + "\n")
            f.write(f"Total merged files:           {len(stats['merged'])}\n")
            f.write(f"Files unique to directory 1:  {len(stats['unique_dir1'])}\n")
            f.write(f"Files unique to directory 2:  {len(stats['unique_dir2'])}\n")
            f.write(f"Errors encountered:           {len(stats['errors'])}\n\n")
            
            if stats['merged']:
                f.write("MERGED FILES\n")
                f.write("-" * 80 + "\n")
                total_merged_bp = 0
                for merge_info in stats['merged']:
                    total_merged_bp += merge_info['merged_len']
                    f.write(f"{merge_info['file1']} ({merge_info['file1_seqs']} seqs, {merge_info['file1_len']} bp)\n")
                    f.write(f"  + {merge_info['file2']} ({merge_info['file2_seqs']} seqs, {merge_info['file2_len']} bp)\n")
                    f.write(f"  = Merged: {merge_info['merged_seqs']} sequences, {merge_info['merged_len']} bp\n\n")
                
                f.write(f"Total bases in merged files: {total_merged_bp:,} bp\n\n")
            
            if stats['unique_dir1']:
                f.write("FILES UNIQUE TO DIRECTORY 1\n")
                f.write("-" * 80 + "\n")
                total_unique1_bp = 0
                for unique_info in stats['unique_dir1']:
                    total_unique1_bp += unique_info['seq_len']
                    f.write(f"{unique_info['file']} ({unique_info['seqs']} seqs, {unique_info['seq_len']:,} bp)\n")
                
                f.write(f"\nTotal bases in unique dir1 files: {total_unique1_bp:,} bp\n\n")
            
            if stats['unique_dir2']:
                f.write("FILES UNIQUE TO DIRECTORY 2\n")
                f.write("-" * 80 + "\n")
                total_unique2_bp = 0
                for unique_info in stats['unique_dir2']:
                    total_unique2_bp += unique_info['seq_len']
                    f.write(f"{unique_info['file']} ({unique_info['seqs']} seqs, {unique_info['seq_len']:,} bp)\n")
                
                f.write(f"\nTotal bases in unique dir2 files: {total_unique2_bp:,} bp\n\n")
            
            if stats['errors']:
                f.write("ERRORS\n")
                f.write("-" * 80 + "\n")
                for error in stats['errors']:
                    f.write(f"- {error}\n")
                f.write("\n")
            
            f.write("=" * 80 + "\n")
        
        print(f"\nSummary report written to: {report_path}")
        
    except Exception as e:
        print(f"Error writing summary report: {e}")


def main():
    """Main function to handle command line arguments and run the merge."""
    parser = argparse.ArgumentParser(
        description="Merge FASTA files from two directories based on matching basenames",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
This script merges FASTA files from two directories. For files with matching
basenames, sequences are concatenated. Files that exist in only one directory
are copied to the output directory.

Matching Strategy:
- Primary basename: "Aco000037" (without special suffix)
- Exact match: Both dirs have "Aco000037.fasta" -> sequences are merged
- Variants: One has "Aco000037.fasta" and other has "Aco000037Brored.fasta" 
  -> both are copied if no exact match exists
- Unique files: Exist in only one directory -> copied to output

Output:
- Merged sequences in output directory
- Detailed summary report (merge_summary.txt)

Examples:
  python merge_fasta_sequences.py -d1 dir1 -d2 dir2 -o output
  python merge_fasta_sequences.py --input_dir1 revised_hybpiper_seq --input_dir2 merged_sequence --output_dir merged_output
        """
    )
    
    parser.add_argument(
        '--input_dir1', '-d1',
        required=True,
        help='First input directory containing FASTA files'
    )
    
    parser.add_argument(
        '--input_dir2', '-d2',
        required=True,
        help='Second input directory containing FASTA files'
    )
    
    parser.add_argument(
        '--output_dir', '-o',
        required=True,
        help='Output directory for merged FASTA files'
    )
    
    args = parser.parse_args()
    
    print("FASTA MERGE SEQUENCE UTILITY")
    print(f"Input dir 1: {args.input_dir1}")
    print(f"Input dir 2: {args.input_dir2}")
    print(f"Output dir: {args.output_dir}")
    
    # Process merge
    stats = process_merge(args.input_dir1, args.input_dir2, args.output_dir)
    
    if stats:
        # Write summary report
        write_summary_report(args.output_dir, stats, args.input_dir1, args.input_dir2)
        
        print("\nMERGE COMPLETE")
        print(f"Merged files: {len(stats['merged'])}")
        print(f"Unique to dir1: {len(stats['unique_dir1'])}")
        print(f"Unique to dir2: {len(stats['unique_dir2'])}")
        print(f"Errors: {len(stats['errors'])}")
        print(f"Summary: {args.output_dir}/merge_summary.txt")
    else:
        print("Error during merge operation")
        sys.exit(1)


if __name__ == "__main__":
    main()
