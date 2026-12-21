#!/bin/bash
# Download one SRA run as paired fastq files.
# Usage: download_srr.sh <SRR_ID> <OUTPUT_DIR> <THREADS>
set -euo pipefail

SRR_ID=$1
OUTPUT_DIR=$2
THREADS=$3

# fasterq-dump needs a lot of scratch space, so keep it out of $HOME
TEMP_DIR="${TMPDIR:-/tmp}/${SRR_ID}_tmp"
mkdir -p "$TEMP_DIR"

fasterq-dump "$SRR_ID" \
    --outdir "$OUTPUT_DIR" \
    --temp "$TEMP_DIR" \
    --split-files \
    --force \
    --threads "$THREADS"

rm -rf "$TEMP_DIR"
