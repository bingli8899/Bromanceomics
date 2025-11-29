# Download SRR data (one specific SRR at a time)

#!/bin/bash
# Usage: ./download_srr.sh <SRR_ID> <OUTPUT_DIR> <THREADS>

SRR_ID=$1
OUTPUT_DIR=$2
THREADS=$3

# Use /nobackup2 for temp files to avoid home directory disk limits
TEMP_DIR="/nobackup2/bingl/srr_tmp/${SRR_ID}_tmp"
mkdir -p "$TEMP_DIR"

fasterq-dump "$SRR_ID" \
    --outdir "$OUTPUT_DIR" \
    --temp "$TEMP_DIR" \
    --split-files \
    --force \
    --threads "$THREADS"

# Clean up temp directory
rm -rf "$TEMP_DIR"