#!/bin/bash

set -e

# Parse arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        --input_folder) input_folder="$2"; shift 2 ;;
        --output_folder) output_folder="$2"; shift 2 ;;
        --reference) reference="$2"; shift 2 ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done

# Validate arguments
if [[ -z "$input_folder" || -z "$output_folder" ]]; then
    echo "Usage: $0 --input_folder <path> --output_folder <path>"
    exit 1
fi

if [[ ! -d "$input_folder" ]]; then
    echo "Error: input_folder does not exist: $input_folder"
    exit 1
fi

# Create output folder if it doesn't exist
mkdir -p "$output_folder"

# Annotate all .fasta files
PLANN_PATH="/nobackup/bingl/PlastomeGenomeAss/software/plann-1.1.2/"
export PATH=/nobackup/bingl/PlastomeGenomeAss/software/plann-1.1.2/lib:$PATH

for fasta_file in "$input_folder"/*.fasta; do
    if [[ -f "$fasta_file" ]]; then
        filename=$(basename "$fasta_file" .fasta)
        echo "Annotating $filename..."
        perl "$PLANN_PATH/plann.pl" -reference "$reference" -fastafile "$fasta_file" -outfile "$output_folder/${filename}_plann_annotated"
    fi
done

echo "Done! Annotated files saved to $output_folder"
