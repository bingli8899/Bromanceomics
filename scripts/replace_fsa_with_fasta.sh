#!/bin/bash

# Compare .fsa files in plann_annotated_output with corresponding .fasta files from plastome folder
# This is just to check if the sequences are identical  

PLANN_OUTPUT_DIR="/nobackup/bingl/PlastomeGenomeAss/plann_annotated_output"
PLASTOME_DIR="/nobackup/bingl/PlastomeGenomeAss/plastome"

for fsa_file in "$PLANN_OUTPUT_DIR"/*_plann_annotated.fsa; do
    if [[ -f "$fsa_file" ]]; then
        # Extract basename and remove "_plann_annotated" suffix
        basename=$(basename "$fsa_file" "_plann_annotated.fsa")
        fasta_file="$PLASTOME_DIR/${basename}.fasta"
        
        if [[ -f "$fasta_file" ]]; then
            # Compare the two files (skip header line)
            fsa_seq=$(sed '1d' "$fsa_file" | tr -d '\n')
            fasta_seq=$(sed '1d' "$fasta_file" | tr -d '\n')
            
            if [[ "$fsa_seq" != "$fasta_seq" ]]; then
                echo "NOT IDENTICAL: $basename"
            else
                echo "IDENTICAL: $basename"
            fi
        else
            echo "NOT FOUND: $fasta_file (for $basename)"
        fi
    fi
done
