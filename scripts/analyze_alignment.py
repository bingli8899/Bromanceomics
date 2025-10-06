"""
Script: analyze_alignment.py

Description:
This script processes a folder of FASTA files to generate detailed statistics for each file using the `seqkit` tool. It then concatenates the statistics into a single summary file and removes the individual stats files to keep the directory clean.

Features:
1. Generates individual statistics files for each FASTA file in the input folder.
2. Concatenates all individual stats files into a single combined file.
3. Removes the individual stats files after concatenation.

Requirements:
- Python 3.x
- `seqkit` installed and available in the system PATH.

Usage:
1. With default output file:
   ```bash
   python analyze_alignment.py --input_folder /path/to/fasta/files
   ```
   This will save the combined stats file as `combined_stats.txt` in the input folder.

2. With custom output file:
   ```bash
   python analyze_alignment.py --input_folder /path/to/fasta/files --output_file /path/to/combined_results.txt
   ```

Example:
Assume the input folder `/data/fasta_files` contains the following files:
- file1.fasta
- file2.fasta

Run the script:
```bash
python analyze_alignment.py --input_folder /data/fasta_files
```

Output:
- Individual stats files: `/data/fasta_files/file1_stats.txt`, `/data/fasta_files/file2_stats.txt`
- Combined stats file: `/data/fasta_files/combined_stats.txt`
- Individual stats files are removed after concatenation.

Author: [Your Name]
Date: October 5, 2025
"""

import os
import subprocess
import argparse
import glob

def get_fasta_statistics(input_file, output_file):
    """
    Use seqkit to generate detailed statistics for each sequence in a fasta file.

    Args:
        input_file (str): Path to the input fasta file.
        output_file (str): Path to the output summary statistics file.
    """
    try:
        # Run seqkit stats command with -a and -T flags for detailed statistics
        command = ["seqkit", "stats", "-a", "-T", input_file, "-o", output_file]
        subprocess.run(command, check=True)
        print(f"Detailed statistics written to {output_file}")
    except subprocess.CalledProcessError as e:
        print(f"Error running seqkit: {e}")
    except FileNotFoundError:
        print("seqkit is not installed or not found in PATH.")

def concatenate_stats_files(input_folder, output_file):
    """
    Concatenate all *_stats.txt files in the input folder into one combined file.
    
    Args:
        input_folder (str): Path to the folder containing stats files.
        output_file (str): Path to the combined output file.
    """
    stats_files = glob.glob(os.path.join(input_folder, "*_stats.txt"))
    
    if not stats_files:
        print("No stats files found to concatenate.")
        return
    
    # Sort files for consistent output
    stats_files.sort()
    
    with open(output_file, 'w') as outfile:
        header_written = False
        
        for i, stats_file in enumerate(stats_files):
            with open(stats_file, 'r') as infile:
                lines = infile.readlines()
                
                if not lines:
                    continue
                
                # Write header only once (from the first file)
                if not header_written:
                    outfile.write(lines[0])  # Header line
                    header_written = True
                
                # Write data lines (skip header for all files)
                for line in lines[1:]:
                    if line.strip():  # Skip empty lines
                        outfile.write(line)
    
    print(f"Concatenated {len(stats_files)} stats files into {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate statistics for fasta files using seqkit and concatenate results.")
    parser.add_argument("--input_folder", type=str, required=True, help="Path to the input folder containing fasta files.")
    parser.add_argument("--output_file", type=str, help="Path to the combined output statistics file. If not provided, will be saved as 'combined_stats.txt' in the input folder.")

    args = parser.parse_args()

    # Set default output file if not provided
    if not args.output_file:
        args.output_file = os.path.join(args.input_folder, "combined_stats.txt")

    # Generate individual stats files
    stats_files_generated = []
    for file in os.listdir(args.input_folder):
        if file.endswith(".fasta") or file.endswith(".fa"):
            input_file = os.path.join(args.input_folder, file)
            output_file = os.path.join(args.input_folder, f"{os.path.splitext(file)[0]}_stats.txt")
            get_fasta_statistics(input_file, output_file)
            stats_files_generated.append(output_file)
    
    # Concatenate all stats files
    if stats_files_generated:
        concatenate_stats_files(args.input_folder, args.output_file)
        
        # Remove individual stats files after concatenation
        for stats_file in stats_files_generated:
            try:
                os.remove(stats_file)
                print(f"Removed individual stats file: {os.path.basename(stats_file)}")
            except OSError as e:
                print(f"Error removing {stats_file}: {e}")
        
        print(f"\nSummary:")
        print(f"- Generated {len(stats_files_generated)} individual stats files")
        print(f"- Combined results saved to: {args.output_file}")
        print(f"- Cleaned up {len(stats_files_generated)} individual stats files")
    else:
        print("No fasta files found in the input folder.")
