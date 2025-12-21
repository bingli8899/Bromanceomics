#!/bin/bash

# Script to trim alignments using trimal
# Usage: ./trim_with_trimal.sh <input_dir> <output_dir> [trimal_options]

INPUT_DIR="$1"
OUTPUT_DIR="$2"

mkdir -p "$OUTPUT_DIR"

count=0
success=0

for fasta_file in "$INPUT_DIR"/*.fasta "$INPUT_DIR"/*.fa "$INPUT_DIR"/*.fna; do
    [ -e "$fasta_file" ] || continue
    
    count=$((count + 1))
    basename=$(basename "$fasta_file" | sed 's/\.[^.]*$//')
    output_file="$OUTPUT_DIR/${basename}_trimed.fasta"
    
    echo "Trimming: $(basename "$fasta_file")"
    
    if trimal -in "$fasta_file" -out "$output_file" -automated1 2>/dev/null; then
        echo "  ✓ Saved to: $(basename "$output_file")"
        success=$((success + 1))
    else
        echo "  ✗ Failed to trim $(basename "$fasta_file")"
        rm -f "$output_file"
    fi
done

echo ""
echo "========================================"
echo "Trimmed $success/$count files"
echo "Output: $OUTPUT_DIR"
