"""Change the header of a FASTA file to the first part of the file name.""" 
# Example: "NC_000932.1.fasta" -> ">NC" or "SRRXX_type.fasta" -> ">SRRXX" 
# Usage: python change_header_name.py --fasta_folder <path_to_fasta_folder> --output_folder <optional_output_folder> 

import sys
import os
import argparse

def change_fasta_header(fasta_path, output_path):
    """Change the header of a FASTA file to the first part of the file name.   """
    base_name = os.path.basename(fasta_path)
    
    if "_" not in base_name:  
        # Plastome reference's typical name is like "NC_000932.1.fasta"   
        header = base_name.split('.')[0]
    else: 
        # Other typical name is like "SRRXX_type.fasta"  
        header = base_name.split('_')[0] 
    
    if fasta_path == output_path:
        raise ValueError("Output path cannot be the same as input path.")
    with open(fasta_path, 'r') as infile, open(output_path, 'w') as outfile:
        for line in infile:
            if line.startswith('>'):
                outfile.write(f'>{header}\n')
            else:
                outfile.write(line)
    print(f'Header changed. Output written to {output_path}')

if __name__ == "__main__":  
    parser = argparse.ArgumentParser(description='Change the header of a FASTA file to the first part of the file name.')
    parser.add_argument('--fasta_folder', type=str, help='Path to the folder containing FASTA files to be processed')
    parser.add_argument('--output_folder', type=str, default=None, help='Optional output folder for modified FASTA files')
    
    args = parser.parse_args()
    fasta_folder = args.fasta_folder
    output_folder = args.output_folder

    os.makedirs(output_folder, exist_ok=True)

    for file in os.listdir(fasta_folder):
        if file.endswith('.fasta'):
            change_fasta_header(os.path.join(fasta_folder, file), output_path= os.path.join(output_folder, file))
