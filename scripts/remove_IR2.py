#!/usr/bin/env python3
"""
Script to remove IR-2 (Inverted Repeat 2) regions from chloroplast genome FASTA files.

Usage: python remove_IR2.py --input_folder <input_folder> --output_folder <output_folder>

This script:
1. Searches for .chloe.sff files in the input folder
2. Extracts IR-2 region coordinates from these files
3. Removes the IR-2 regions from corresponding .chloe.fa files using seqkit subseq
4. Post-processes sequences to replace long repeats with N's (helps identify filled-in regions)
5. Outputs modified FASTA files to the output folder with "_IR2_removed" suffix

Requirements:
- seqkit: https://bioinf.shenwei.me/seqkit/
"""

import sys
import os
import re
import subprocess
import tempfile
import argparse
from pathlib import Path

def parse_sff_file(sff_path):
    """
    Parse a .chloe.sff file to extract IR-2 region coordinates.
    Args:
        sff_path (str): Path to the .chloe.sff file
    Returns:
        tuple: (start_pos, length) of IR-2 region, or (None, None) if not found
    """
    try:
        with open(sff_path, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                    
                parts = line.split('\t')
                if len(parts) >= 4:
                    # Check if this is an IR-2 line
                    if parts[0].startswith('IR-2'):
                        # parts[1] should be '-' (strand)
                        # parts[2] should be start position
                        # parts[3] should be length
                        try:
                            start_pos = int(parts[2])
                            length = int(parts[3])
                            print("For file ", sff_path)
                            print(f"Found IR-2 region: start={start_pos}, length={length}")
                            return start_pos, length
                        except ValueError:
                            continue
        
        print(f"Warning: No IR-2 region found in {sff_path}")
        return None, None
        
    except FileNotFoundError:
        print(f"Error: SFF file not found: {sff_path}")
        return None, None
    except Exception as e:
        print(f"Error parsing SFF file {sff_path}: {e}")
        return None, None


def check_seqkit():
    """
    Check if seqkit is available in the system.
    Returns:
        bool: True if seqkit is available, False otherwise
    """
    try:
        result = subprocess.run(['seqkit', 'version'], 
                              capture_output=True, text=True, check=True)
        print(f"Using seqkit version: {result.stdout.strip()}")
        return True
    except (subprocess.CalledProcessError, FileNotFoundError):
        print("Error: seqkit not found. Please install seqkit first.")
        print("Visit: https://bioinf.shenwei.me/seqkit/download/")
        return False


def get_sequence_length(fasta_path):
    """
    Get the length of the sequence in a FASTA file using seqkit.
    
    Args:
        fasta_path (str): Path to the FASTA file
        
    Returns:
        int: Length of the sequence, or None if error
    """
    try:
        cmd = ['seqkit', 'stats', '-T', str(fasta_path)]
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        
        # Parse the output (tab-separated format)
        lines = result.stdout.strip().split('\n')
        if len(lines) >= 2:  # Header + data line
            data = lines[1].split('\t')
            if len(data) >= 5:  # Should have at least 5 columns including sum_len
                return int(data[4])  # sum_len is the 5th column (index 4)
        
        return None
        
    except (subprocess.CalledProcessError, ValueError, IndexError) as e:
        print(f"Error getting sequence length: {e}")
        return None


def remove_ir2_region_seqkit(input_fasta, output_fasta, start_pos, length):
    """
    Remove IR-2 region from the sequence using seqkit subseq.
    
    Args:
        input_fasta (str): Path to input FASTA file
        output_fasta (str): Path to output FASTA file
        start_pos (int): Start position of IR-2 (1-based)
        length (int): Length of IR-2 region
        
    Returns:
        bool: True if successful, False otherwise
    """
    try:
        # Get the total sequence length
        seq_length = get_sequence_length(input_fasta)
        if seq_length is None:
            print(f"Error: Could not determine sequence length for {input_fasta}")
            return False
        
        print(f"Original sequence length: {seq_length} bp")
        print(f"IR-2 region: positions {start_pos}-{start_pos + length - 1} ({length} bp)")
        
        # Validate coordinates
        if start_pos < 1 or start_pos + length - 1 > seq_length:
            print(f"Warning: IR-2 coordinates ({start_pos}, {length}) exceed sequence length ({seq_length})")
            return False
        
        # Create temporary files for the two parts
        with tempfile.NamedTemporaryFile(mode='w', suffix='.fa', delete=False) as temp1, \
             tempfile.NamedTemporaryFile(mode='w', suffix='.fa', delete=False) as temp2:
            
            temp1_path = temp1.name
            temp2_path = temp2.name
        
        try:
            # Extract part before IR-2 (if exists)
            if start_pos > 1:
                cmd1 = ['seqkit', 'subseq', '-r', f'1:{start_pos-1}', str(input_fasta)]
                with open(temp1_path, 'w') as f:
                    subprocess.run(cmd1, stdout=f, check=True)
            else:
                # No sequence before IR-2, create empty file
                with open(temp1_path, 'w') as f:
                    pass
            
            # Extract part after IR-2 (if exists)
            end_pos = start_pos + length - 1
            if end_pos < seq_length:
                cmd2 = ['seqkit', 'subseq', '-r', f'{end_pos+1}:{seq_length}', str(input_fasta)]
                with open(temp2_path, 'w') as f:
                    subprocess.run(cmd2, stdout=f, check=True)
            else:
                # No sequence after IR-2, create empty file
                with open(temp2_path, 'w') as f:
                    pass
            
            # Concatenate the two parts
            # First, get the header from the original file
            with open(input_fasta, 'r') as f:
                header = f.readline().strip()
            
            with open(output_fasta, 'w') as out_f:
                out_f.write(header + '\n')
                
                # Write sequence from part 1
                if os.path.getsize(temp1_path) > 0:
                    with open(temp1_path, 'r') as f:
                        lines = f.readlines()
                        for line in lines[1:]:  # Skip header
                            out_f.write(line)
                
                # Write sequence from part 2
                if os.path.getsize(temp2_path) > 0:
                    with open(temp2_path, 'r') as f:
                        lines = f.readlines()
                        for line in lines[1:]:  # Skip header
                            out_f.write(line)
            
            # Get the new sequence length
            new_seq_length = get_sequence_length(output_fasta)
            if new_seq_length is not None:
                print(f"New sequence length: {new_seq_length} bp")
                print(f"Removed {seq_length - new_seq_length} bp")
            
            return True
            
        finally:
            # Clean up temporary files
            try:
                os.unlink(temp1_path)
                os.unlink(temp2_path)
            except OSError:
                pass
                
    except subprocess.CalledProcessError as e:
        print(f"Error running seqkit: {e}")
        return False
    except Exception as e:
        print(f"Error in remove_ir2_region_seqkit: {e}")
        return False


def replace_long_repeats_with_n(sequence, threshold=3):
    """
    Replace long stretches of identical bases with 'N's.
    
    This helps identify regions where annotation software may have filled in
    missing bases with repeated sequences.
    
    Args:
        sequence (str): DNA sequence
        threshold (int): Minimum length of identical bases to replace (default:30)
        
    Returns:
        tuple: (modified_sequence, num_replacements, total_bases_replaced)
    """
    if threshold < 1:
        return sequence, 0, 0
    
    # Pattern to match runs of identical bases (A, T, G, C)
    # This will match runs of the same base that are >= threshold length
    pattern = r'([ATGC])\1{' + str(threshold - 1) + r',}'
    
    modified_sequence = sequence
    replacements = []
    
    # Find all matches
    for match in re.finditer(pattern, sequence, re.IGNORECASE):
        start, end = match.span()
        length = end - start
        base = match.group(1).upper()
        replacements.append((start, end, length, base))
    
    if replacements:
        print(f"Found {len(replacements)} long repeat regions (>= {threshold} bp):")
        
        # Replace from end to start to maintain position indices
        for start, end, length, base in reversed(replacements):
            print(f"  Position {start+1}-{end}: {length} consecutive {base}'s")
            # Replace with N's
            modified_sequence = modified_sequence[:start] + 'N' * length + modified_sequence[end:]
        
        total_replaced = sum(rep[2] for rep in replacements)
        print(f"Replaced {total_replaced} bases with N's in {len(replacements)} regions")
        
        return modified_sequence, len(replacements), total_replaced
    else:
        print(f"No long repeat regions (>= {threshold} bp) found")
        return sequence, 0, 0


def post_process_sequence(fasta_file, threshold=30):
    """
    Post-process a FASTA file to replace long repeats with N's.
    
    Args:
        fasta_file (str): Path to FASTA file to process
        threshold (int): Minimum length of identical bases to replace
        
    Returns:
        bool: True if processing was successful, False otherwise
    """
    try:
        # Read the FASTA file
        with open(fasta_file, 'r') as f:
            lines = f.readlines()
        
        if not lines:
            print(f"Warning: Empty file {fasta_file}")
            return False
        
        # Extract header and sequence
        header = lines[0].strip()
        sequence = ''.join(line.strip() for line in lines[1:])
        
        print(f"Post-processing sequence (length: {len(sequence)} bp)")
        
        # Replace long repeats
        modified_sequence, num_replacements, total_replaced = replace_long_repeats_with_n(sequence, threshold)
        
        # Write back to file only if there were changes
        if num_replacements > 0:
            with open(fasta_file, 'w') as f:
                f.write(header + '\n')
                # Write sequence with proper line wrapping (80 characters per line)
                for i in range(0, len(modified_sequence), 80):
                    f.write(modified_sequence[i:i+80] + '\n')
            
            print(f"Updated {fasta_file} with N-replacements")
        
        return True
        
    except Exception as e:
        print(f"Error post-processing {fasta_file}: {e}")
        return False


def process_files(input_folder, output_folder, repeat_threshold=30):
    """
    Process all .chloe.fa files in the input folder.
    
    Args:
        input_folder (str): Input directory path
        output_folder (str): Output directory path
        repeat_threshold (int): Threshold for replacing long repeats with N's (default: 30)
    """
    input_path = Path(input_folder)
    output_path = Path(output_folder)
    
    # Check if seqkit is available
    if not check_seqkit():
        return
    
    # Create output directory if it doesn't exist
    output_path.mkdir(parents=True, exist_ok=True)
    
    # Find all .chloe.fa files
    fasta_files = list(input_path.glob("*.chloe.fa"))
    
    if not fasta_files:
        print(f"No .chloe.fa files found in {input_folder}")
        return
    
    print(f"Found {len(fasta_files)} .chloe.fa files to process")
    
    processed_count = 0
    
    for fasta_file in fasta_files:
        # Extract the ID from filename (remove .chloe.fa extension)
        file_id = fasta_file.stem.replace('.chloe', '')
        
        # Look for corresponding .sff file
        sff_file = input_path / f"{file_id}.chloe.sff"
        
        print(f"\nProcessing: {fasta_file.name}")
        print(f"Looking for SFF file: {sff_file.name}")
        
        if not sff_file.exists():
            print(f"Warning: SFF file not found for {fasta_file.name}, skipping...")
            continue
        
        # Parse SFF file to get IR-2 coordinates
        start_pos, length = parse_sff_file(sff_file)
        
        if start_pos is None or length is None:
            print(f"Skipping {fasta_file.name} - no valid IR-2 coordinates found")
            continue
        
        # Use seqkit to remove IR-2 region
        # Add "_IR2_removed" to the output filename
        output_filename = fasta_file.stem + "_IR2_removed" + fasta_file.suffix
        output_file = output_path / output_filename
        success = remove_ir2_region_seqkit(fasta_file, output_file, start_pos, length)
        
        if success:
            # Post-process the output file to replace long repeats with N's
            print(f"Post-processing {output_file.name} (replacing long repeats with N's)...")
            post_process_success = post_process_sequence(output_file, repeat_threshold)
            
            if post_process_success:
                print(f"Successfully processed {fasta_file.name}")
                processed_count += 1
            else:
                print(f"IR-2 removal succeeded but post-processing failed for {fasta_file.name}")
                processed_count += 1  # Still count as processed since IR-2 removal worked
        else:
            print(f"Failed to process {fasta_file.name}")
    
    print(f"\nProcessing complete. Successfully processed {processed_count} files.")


def main():
    """Main function to handle command line arguments and run the script."""
    parser = argparse.ArgumentParser(
        description="Remove IR-2 regions from chloroplast genome FASTA files",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
This script removes IR-2 regions from .chloe.fa files based on
coordinates found in corresponding .chloe.sff files. It also post-processes
the sequences to replace long stretches of identical bases with N's, which
helps identify regions where annotation software may have filled in missing bases.

Requirements:
- seqkit: https://bioinf.shenwei.me/seqkit/

Examples:
  python remove_IR2.py --input_folder chloe_annotations --output_folder output
  python remove_IR2.py -i input_data -o processed_data
  python remove_IR2.py -i input_data -o processed_data --repeat_threshold 25
        """
    )
    
    parser.add_argument(
        '--input_folder', '-i',
        required=True,
        help='Input folder containing .chloe.fa and .chloe.sff files'
    )
    
    parser.add_argument(
        '--output_folder', '-o',
        required=True,
        help='Output folder for processed FASTA files'
    )
    
    parser.add_argument(
        '--repeat_threshold', '-r',
        type=int,
        default=30,
        help='Threshold for replacing long repeats with N\'s (default: 30)'
    )
    
    args = parser.parse_args()
    
    # Validate input folder
    if not os.path.isdir(args.input_folder):
        print(f"Error: Input folder does not exist: {args.input_folder}")
        sys.exit(1)
    
    print(f"Input folder: {args.input_folder}")
    print(f"Output folder: {args.output_folder}")
    print(f"Repeat threshold: {args.repeat_threshold}")
    
    process_files(args.input_folder, args.output_folder, args.repeat_threshold)


if __name__ == "__main__":
    main()