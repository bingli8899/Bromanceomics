#!/bin/bash
# Annotate every plastome in a folder with plann, using an annotated GenBank reference.
# Usage: annotate_plann.sh --input_folder <dir> --output_folder <dir> --reference <ref.gb>
# Set PLANN_DIR to the plann-1.1.2 folder.
set -e

PLANN_DIR="${PLANN_DIR:-plann-1.1.2}"

while [[ $# -gt 0 ]]; do
    case $1 in
        --input_folder) input_folder="$2"; shift 2 ;;
        --output_folder) output_folder="$2"; shift 2 ;;
        --reference) reference="$2"; shift 2 ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done

if [[ -z "$input_folder" || -z "$output_folder" || -z "$reference" ]]; then
    echo "Usage: $0 --input_folder <dir> --output_folder <dir> --reference <ref.gb>"
    exit 1
fi

mkdir -p "$output_folder"
export PATH="$PLANN_DIR/lib:$PATH"

for fasta_file in "$input_folder"/*.fasta; do
    filename=$(basename "$fasta_file" .fasta)
    echo "Annotating $filename"
    perl "$PLANN_DIR/plann.pl" -reference "$reference" -fastafile "$fasta_file" \
        -outfile "$output_folder/${filename}_plann_annotated"
done
