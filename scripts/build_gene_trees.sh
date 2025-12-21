#!/bin/bash

# Script to build individual gene trees using IQ-TREE2
# Usage: ./build_gene_trees.sh --input_folder <path_to_folder>

# Note: 'set -e' removed to allow script to continue even if iqtree2 fails

# Default values
INPUT_FOLDER=""
BOOTSTRAP=1000
MODEL="MFP"

# Parse command line arguments
if [ $# -eq 0 ]; then
    echo "Error: input_folder is required"
    echo "Usage: $0 <input_folder>"
    exit 1
fi

INPUT_FOLDER="$1"

# Validate input folder
if [ -z "$INPUT_FOLDER" ]; then
    echo "Error: --input_folder is required"
    echo "Usage: $0 --input_folder <path_to_folder>"
    exit 1
fi

if [ ! -d "$INPUT_FOLDER" ]; then
    echo "Error: Input folder does not exist: $INPUT_FOLDER"
    exit 1
fi

# Count FASTA files
FASTA_COUNT=$(find "$INPUT_FOLDER" -maxdepth 1 -name "*.fasta" -type f | wc -l)

if [ "$FASTA_COUNT" -eq 0 ]; then
    echo "Error: No *.fasta files found in $INPUT_FOLDER"
    exit 1
fi

echo "Found $FASTA_COUNT FASTA file(s) in $INPUT_FOLDER"
echo "Building gene trees with parameters: -B $BOOTSTRAP -bnni -m $MODEL -T auto"
echo "---"

# Parallel processing parameters
MAX_PARALLEL_JOBS=10
CORES_PER_JOB=2

# Create a temporary directory for job tracking
TEMP_DIR=$(mktemp -d)
trap "rm -rf $TEMP_DIR" EXIT

# Counter for parallel jobs
JOB_COUNT=0

# Process each FASTA file in parallel batches
for fasta_file in "$INPUT_FOLDER"/*.fasta; do
    if [ -f "$fasta_file" ]; then
        filename=$(basename "$fasta_file")
        basename="${filename%.fasta}"
        
        # Check if FASTA file has at least 3 sequences
        seq_count=$(grep -c "^>" "$fasta_file")
        
        if [ "$seq_count" -lt 4 ]; then
            echo "⊘ Skipped: $basename (only $seq_count sequence(s), minimum 3 required)"
            continue
        fi
        
        # Wait if we've reached max parallel jobs
        while [ $(jobs -r -p | wc -l) -ge $MAX_PARALLEL_JOBS ]; do
            sleep 1
        done
        
        echo "Processing: $filename ($seq_count sequences) [Parallel Job]"
        
        # Run iq-tree2 in background with error handling
        (
            # Create unique output directory to prevent file conflicts
            OUTPUT_DIR="${INPUT_FOLDER}/${basename}_output_$$_${RANDOM}"
            mkdir -p "$OUTPUT_DIR"
            
            iqtree2 -s "$fasta_file" \
                    -B $BOOTSTRAP \
                    -bnni \
                    -m $MODEL \
                    -pre "${OUTPUT_DIR}/${basename}_tree" \
                    -T $CORES_PER_JOB \
                    -redo 2>&1 > "$TEMP_DIR/${basename}.log"
            
            EXIT_CODE=$?
            
            # Move output files to final location
            if [ $EXIT_CODE -eq 0 ]; then
                mv "${OUTPUT_DIR}"/* "${INPUT_FOLDER}/" 2>/dev/null || true
                rmdir "$OUTPUT_DIR" 2>/dev/null || true
                echo "✓ Completed: $basename"
            else
                echo "✗ Failed: $basename (Exit code: $EXIT_CODE)"
                echo "  Log: $TEMP_DIR/${basename}.log"
                # Clean up failed output directory
                rm -rf "$OUTPUT_DIR" 2>/dev/null || true
            fi
        ) &
        
        JOB_COUNT=$((JOB_COUNT + 1))
    fi
done

# Wait for all remaining background jobs to complete
echo "Waiting for remaining jobs to complete..."
wait

echo "---"
echo "Gene tree building completed! (Processed $JOB_COUNT files in parallel batches)"
