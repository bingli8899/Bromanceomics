#!/bin/bash
# HybPiper batch processing script for DNA assembly
# Usage: ./run_hybpiper.sh --namelist <namelist.txt> --bait <bait_fasta> --input_folder <read_folder> [--threads <num>] [--output <dir>]
# 
# The script will look for reads in the input_folder matching: <sample_name>*.fastq
#
# Example:
# ./run_hybpiper.sh --namelist namelist.txt --bait targets.fasta --input_folder ./reads --threads 8 --output results

set -e

# Default values
THREADS=8
OUTPUT_DIR="./hybpiper_output"
STATS_OUTPUT="hybpiper_stats"
SEQUENCE_OUTPUT="hybpiper_sequences"

# Function to display usage
usage() {
    echo "Usage: $0 --namelist <namelist.txt> --bait <bait_fasta> --input_folder <read_folder> [OPTIONS]"
    echo ""
    echo "Required arguments:"
    echo "  --namelist <file>      Text file with sample names (one per line)"
    echo "  --bait <fasta>         FASTA file with target genes/sequences"
    echo "  --input_folder <dir>   Directory containing read files"
    echo ""
    echo "Optional arguments:"
    echo "  --threads <num>        Number of threads to use (default: 8)"
    echo "  --output <dir>         Output directory (default: ./hybpiper_output)"
    echo "  --no-intronerate       Skip Intronerate analysis"
    echo "  -h, --help             Display this help message"
    echo ""
    echo "Note: Read files should be named as <sample_name>*.fastq in the input_folder"
    exit 1
}

# Parse arguments
if [ $# -eq 0 ]; then
    usage
fi

while [[ $# -gt 0 ]]; do
    case $1 in
        --namelist)
            NAMELIST="$2"
            shift 2
            ;;
        --bait)
            BAIT_FASTA="$2"
            shift 2
            ;;
        --input_folder)
            INPUT_FOLDER="$2"
            shift 2
            ;;
        --threads)
            THREADS="$2"
            shift 2
            ;;
        --output)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        --no-intronerate)
            NO_INTRONERATE="--no_intronerate"
            shift
            ;;
        -h|--help)
            usage
            ;;
        *)
            echo "Unknown option: $1"
            usage
            ;;
    esac
done

# Check required arguments
if [ -z "$NAMELIST" ] || [ -z "$BAIT_FASTA" ] || [ -z "$INPUT_FOLDER" ]; then
    echo "Error: Missing required arguments"
    usage
fi

# Check if files exist
if [ ! -f "$NAMELIST" ]; then
    echo "Error: Namelist file '$NAMELIST' not found"
    exit 1
fi

if [ ! -f "$BAIT_FASTA" ]; then
    echo "Error: Bait FASTA file '$BAIT_FASTA' not found"
    exit 1
fi

if [ ! -d "$INPUT_FOLDER" ]; then
    echo "Error: Input folder '$INPUT_FOLDER' not found"
    exit 1
fi

# Set default target type if not specified (nucleotide with BWA)
TARGET_TYPE=${TARGET_TYPE:--t_dna}
USE_BWA=${USE_BWA:---bwa}

# Create output directories
mkdir -p "$OUTPUT_DIR"
mkdir -p "$STATS_OUTPUT"
mkdir -p "$SEQUENCE_OUTPUT"

echo "=========================================="
echo "HybPiper DNA Assembly Pipeline"
echo "=========================================="
echo "Namelist: $NAMELIST"
echo "DNA Bait FASTA: $BAIT_FASTA"
echo "Input folder: $INPUT_FOLDER"
echo "Mapping tool: BWA"
echo "Threads: $THREADS"
echo "Output directory: $OUTPUT_DIR"
echo "=========================================="
echo ""

# Counter for processed samples
SAMPLE_COUNT=0
SUCCESS_COUNT=0
FAILED_SAMPLES=()

# Process each sample from the namelist
while IFS= read -r sample_name || [ -n "$sample_name" ]; do
    # Skip empty lines and comments
    [[ -z "$sample_name" || "$sample_name" =~ ^# ]] && continue
    
    # Trim whitespace
    sample_name=$(echo "$sample_name" | xargs)
    
    SAMPLE_COUNT=$((SAMPLE_COUNT + 1))
    
    echo ""
    echo "========================================"
    echo "Processing sample: $sample_name"
    echo "========================================"
    
    # Run hybpiper assemble for DNA sequences
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Starting HybPiper DNA assembly for $sample_name..."
    
    if hybpiper assemble \
        -t_dna "$BAIT_FASTA" \
        -r "$INPUT_FOLDER"/"$sample_name"*_R*.fastq.gz \
        --prefix "$sample_name" \
        --bwa \
        --cpu "$THREADS" \
        --force_overwrite \
        $NO_INTRONERATE; then
        
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] Successfully completed assembly for $sample_name"
        SUCCESS_COUNT=$((SUCCESS_COUNT + 1))
        
        # Move output to output directory
        if [ -d "$sample_name" ]; then
            mv "$sample_name" "$OUTPUT_DIR/"
        fi
    else
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] ERROR: Failed to assemble $sample_name"
        FAILED_SAMPLES+=("$sample_name")
    fi
    
    echo ""
    
done < "$NAMELIST"

echo "=========================================="
echo "Assembly Phase Complete"
echo "=========================================="
echo "Total samples: $SAMPLE_COUNT"
echo "Successful: $SUCCESS_COUNT"
echo "Failed: $((SAMPLE_COUNT - SUCCESS_COUNT))"

if [ ${#FAILED_SAMPLES[@]} -gt 0 ]; then
    echo "Failed samples:"
    for sample in "${FAILED_SAMPLES[@]}"; do
        echo "  - $sample"
    done
fi
echo ""

# Generate statistics
echo "=========================================="
echo "Generating Summary Statistics"
echo "=========================================="

SAMPLE_LIST_FILE="/tmp/hybpiper_sample_list_$$.txt"
cat "$NAMELIST" | grep -v "^#" | grep -v "^$" > "$SAMPLE_LIST_FILE"

# Create the sample names argument for hybpiper stats
SAMPLE_NAMES=$(grep -v "^#" "$NAMELIST" | grep -v "^$" | xargs)

if hybpiper stats \
    -t_dna "$BAIT_FASTA" \
    gene \
    $(for sample in $SAMPLE_NAMES; do echo "--sample_name $sample"; done); then
    
    # Move stats files
    [ -f "seq_lengths.tsv" ] && mv "seq_lengths.tsv" "$STATS_OUTPUT/"
    [ -f "hybpiper_stats.tsv" ] && mv "hybpiper_stats.tsv" "$STATS_OUTPUT/"
    
    echo "Statistics generated successfully"
    echo "Output files:"
    echo "  - $STATS_OUTPUT/seq_lengths.tsv"
    echo "  - $STATS_OUTPUT/hybpiper_stats.tsv"
else
    echo "Warning: Failed to generate statistics"
fi
echo ""

# Generate recovery heatmap
echo "=========================================="
echo "Generating Recovery Heatmap"
echo "=========================================="

if [ -f "$STATS_OUTPUT/seq_lengths.tsv" ]; then
    if hybpiper recovery_heatmap "$STATS_OUTPUT/seq_lengths.tsv" \
        --output "$STATS_OUTPUT/recovery_heatmap.png"; then
        echo "Recovery heatmap generated: $STATS_OUTPUT/recovery_heatmap.png"
    else
        echo "Warning: Failed to generate recovery heatmap"
    fi
else
    echo "Warning: seq_lengths.tsv not found, skipping heatmap generation"
fi
echo ""

# Retrieve sequences
echo "=========================================="
echo "Retrieving Sequences"
echo "=========================================="

if hybpiper retrieve_sequences dna \
    -t_dna "$BAIT_FASTA" \
    $(for sample in $SAMPLE_NAMES; do echo "--sample_name $sample"; done) \
    --fasta_dir "$SEQUENCE_OUTPUT"; then
    
    echo "Sequences retrieved successfully"
    echo "Output directory: $SEQUENCE_OUTPUT/"
else
    echo "Warning: Failed to retrieve sequences"
fi

# Cleanup
rm -f "$SAMPLE_LIST_FILE"

echo "=========================================="
echo "HybPiper Pipeline Complete!"
echo "=========================================="
echo "Output files located in:"
echo "  - Assemblies: $OUTPUT_DIR/"
echo "  - Statistics: $STATS_OUTPUT/"
echo "  - Sequences: $SEQUENCE_OUTPUT/"
echo "=========================================="
