"""
Script to annotate all FASTA files in a folder using chloe.jl
Handles special cases for sequence headers containing NA
Usage:
    python annotate_chole.py 
        --input_folder <input_folder>
        --output_folder <output_folder>
"""

import os
import subprocess
import glob
import argparse

# Set the path to your chloe.jl script
CHLOE_PATH = "/u/b/i/bingl/private/software/chloe_plastome_annotation/chloe/chloe.jl"

# Because Chloe does not recognize the "_" in file names, 
# if sequence header has "_", it will only keep the part before "_" 
# This is fine for SRR files, but not file for NC files 
def remove_underscores_from_seq_headers_with_NC(fasta_file): 
    with open(fasta_file, "r") as f:
        lines = f.readlines()
    
    # Check if any line starts with ">NC_"
    has_nc_headers = any(line.startswith(">NC_") for line in lines)
    
    if has_nc_headers: 
        with open(fasta_file, "w") as f:
            for line in lines:
                if line.startswith(">NC"): # only for lines starting with NC 
                    line = line.replace("_", "")  # remove all "_" in the line 
                    print("Modified header:", line.strip())
                f.write(line)
    else: 
        print(f"No modification needed for {fasta_file}") 

def annotate_folder(input_folder, output_folder):
    os.makedirs(output_folder, exist_ok=True)
    fasta_files = glob.glob(os.path.join(input_folder, "*.fasta"))
    
    # Change to the chloe directory before running Julia
    chloe_dir = "/u/b/i/bingl/private/software/chloe_plastome_annotation/chloe"
    original_dir = os.getcwd()
    
    try:
        os.chdir(chloe_dir)
        for fasta in fasta_files:
            # Convert relative paths to absolute paths
            abs_fasta = os.path.abspath(os.path.join(original_dir, fasta))
            abs_output = os.path.abspath(os.path.join(original_dir, output_folder))
            
            cmd = [
                "julia", "--project=.", CHLOE_PATH, "annotate",
                "-o", abs_output,
                "--sff", 
                abs_fasta
            ]
            print("Running:", " ".join(cmd))
            subprocess.run(cmd, check=True)
    finally:
        os.chdir(original_dir)

def main(): 
    parser = argparse.ArgumentParser(description="Annotate all FASTA files in a folder using chloe.jl")
    parser.add_argument("--input_folder", type=str, help="Path to the input folder containing FASTA files")
    parser.add_argument("--output_folder", type=str, help="Path to the output folder for annotated files")
    args = parser.parse_args()

    if args.output_folder is None: 
        args.output_folder = "chloe_annotations"

    os.makedirs(args.output_folder, exist_ok=True) 

    # remove "_" from sequence headers for NC files 
    for file in os.listdir(args.input_folder): 
        if file.endswith(".fasta"): 
            if "NC" in file: 
                remove_underscores_from_seq_headers_with_NC(os.path.join(args.input_folder, file)) 

    annotate_folder(args.input_folder, args.output_folder)

if __name__ == "__main__":
    main()
