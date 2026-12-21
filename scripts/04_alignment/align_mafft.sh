#!/bin/bash
# Align every fasta file in a folder with MAFFT.
# Usage: align_mafft.sh <input_dir> <output_dir> [threads]

INPUT_DIR="$1"
OUTPUT_DIR="$2"
threads="${3:-1}"

mkdir -p "$OUTPUT_DIR"

for fasta_file in "$INPUT_DIR"/*.fasta; do
    [ -e "$fasta_file" ] || continue
    name=$(basename "$fasta_file" .fasta)
    # --adjustdirectionaccurately fixes sequences on the opposite strand.
    # These are the flags of the original script; no MAFFT log was kept, and
    # --auto (named in the manuscript) was not in the final version of it.
    if ! mafft --thread "$threads" --reorder --adjustdirectionaccurately \
            "$fasta_file" > "$OUTPUT_DIR/${name}_mafft.fasta" 2>/dev/null; then
        echo "mafft failed: $name"
        rm -f "$OUTPUT_DIR/${name}_mafft.fasta"
    fi
done

# mafft marks reverse-complemented sequences with "_R_"; drop it so names match again
sed -i 's/^>_R_/>/' "$OUTPUT_DIR"/*_mafft.fasta
