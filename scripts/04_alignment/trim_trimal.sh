#!/bin/bash
# Trim every alignment in a folder with trimAl -automated1.
# Usage: trim_trimal.sh <input_dir> <output_dir>

INPUT_DIR="$1"
OUTPUT_DIR="$2"
mkdir -p "$OUTPUT_DIR"

for fasta_file in "$INPUT_DIR"/*.fasta; do
    [ -e "$fasta_file" ] || continue
    name=$(basename "$fasta_file" .fasta)
    trimal -in "$fasta_file" -out "$OUTPUT_DIR/${name}_trimed.fasta" -automated1 \
        || echo "trimal failed: $name"
done
