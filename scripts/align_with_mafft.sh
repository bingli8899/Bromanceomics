#!/bin/bash

# Script to align FASTA files using MAFFT
# Usage: ./align_with_mafft.sh <input_dir> <output_dir> [threads]

INPUT_DIR="$1"
OUTPUT_DIR="$2"
threads="${3:-1}"

# Check if input directory exists
if [ ! -d "$INPUT_DIR" ]; then
    echo "Error: Input directory '$INPUT_DIR' does not exist"
    exit 1
fi

# Create output directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"

# Check if MAFFT is installed
if ! command -v mafft &> /dev/null; then
    echo "Error: MAFFT is not installed or not in PATH"
    exit 1
fi

# Counter for processed files
count=0
success=0
failed=0

# Process all FASTA files in input directory
for fasta_file in "$INPUT_DIR"/*.fasta "$INPUT_DIR"/*.fa "$INPUT_DIR"/*.fna; do
    # Skip if file doesn't exist (glob pattern didn't match)
    [ -e "$fasta_file" ] || continue
    
    count=$((count + 1))
    basename=$(basename "$fasta_file" | sed 's/\.[^.]*$//')
    output_file="$OUTPUT_DIR/${basename}_mafft.fasta"
    
    echo "Processing: $(basename "$fasta_file") ... "
    
    if mafft --thread "$threads" --reorder --adjustdirectionaccurately "$fasta_file" > "$output_file" 2>/dev/null; then
        echo "   Saved to: $(basename "$output_file")"
        success=$((success + 1))
    else
        echo "  Failed to align $(basename "$fasta_file")"
        rm -f "$output_file"
        failed=$((failed + 1))
    fi
done

echo ""
echo "========================================"
echo "MAFFT Alignment Summary"
echo "========================================"
echo "Total files processed: $count"
echo "Successful alignments: $success"
echo "Failed alignments: $failed"
echo "Output directory: $OUTPUT_DIR"
