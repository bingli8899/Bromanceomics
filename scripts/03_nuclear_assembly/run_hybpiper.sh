#!/bin/bash
# Assemble the Bromeliad1815 loci with HybPiper (BWA + SPAdes) for a list of samples,
# then collect the stats and the recovered sequences.
# Usage: run_hybpiper.sh --namelist <samples.txt> --bait <targets.fasta> --input_folder <reads> [--threads N] [--output DIR]
# Reads are <sample>_wgs_cleaned_{1,2}.fastq.gz from download_clean_reads.sh.
set -e

THREADS=8
OUTPUT_DIR="./hybpiper_output"

while [[ $# -gt 0 ]]; do
    case $1 in
        --namelist) NAMELIST="$2"; shift 2 ;;
        --bait) BAIT_FASTA="$2"; shift 2 ;;
        --input_folder) INPUT_FOLDER="$2"; shift 2 ;;
        --threads) THREADS="$2"; shift 2 ;;
        --output) OUTPUT_DIR="$2"; shift 2 ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done

if [ -z "$NAMELIST" ] || [ -z "$BAIT_FASTA" ] || [ -z "$INPUT_FOLDER" ]; then
    echo "Usage: $0 --namelist <samples.txt> --bait <targets.fasta> --input_folder <reads>"
    exit 1
fi

NAMELIST=$(realpath "$NAMELIST")
BAIT_FASTA=$(realpath "$BAIT_FASTA")
INPUT_FOLDER=$(realpath "$INPUT_FOLDER")
mkdir -p "$OUTPUT_DIR" hybpiper_stats hybpiper_sequences
STATS_DIR=$(realpath hybpiper_stats)
SEQUENCE_DIR=$(realpath hybpiper_sequences)
SAMPLE_LIST=$(realpath "$OUTPUT_DIR")/assembled_samples.txt
: > "$SAMPLE_LIST"

while IFS= read -r sample || [ -n "$sample" ]; do
    [[ -z "$sample" || "$sample" =~ ^# ]] && continue
    sample=$(echo "$sample" | xargs)

    if hybpiper assemble \
        -t_dna "$BAIT_FASTA" \
        -r "$INPUT_FOLDER/${sample}_wgs_cleaned_1.fastq.gz" \
           "$INPUT_FOLDER/${sample}_wgs_cleaned_2.fastq.gz" \
        --prefix "$sample" \
        --bwa \
        --cpu "$THREADS" \
        --force_overwrite; then
        mv "$sample" "$OUTPUT_DIR/"
        echo "$sample" >> "$SAMPLE_LIST"
    else
        echo "assembly failed: $sample"
    fi
done < "$NAMELIST"

# hybpiper stats and retrieve_sequences look for the sample folders in the current directory
cd "$OUTPUT_DIR"
[ -s "$SAMPLE_LIST" ] || { echo "No samples assembled"; exit 1; }
hybpiper stats -t_dna "$BAIT_FASTA" gene "$SAMPLE_LIST"
mv seq_lengths.tsv hybpiper_stats.tsv "$STATS_DIR/"
hybpiper recovery_heatmap "$STATS_DIR/seq_lengths.tsv"
hybpiper retrieve_sequences dna -t_dna "$BAIT_FASTA" --sample_names "$SAMPLE_LIST" \
    --fasta_dir "$SEQUENCE_DIR"
