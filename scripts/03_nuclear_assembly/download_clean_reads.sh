#!/bin/bash
# Download and clean the SRA runs used for the nuclear dataset.
# Usage: download_clean_reads.sh <accession_list.txt> <raw_dir> <cleaned_dir>
# One accession per line; lines starting with # are skipped.
set -euo pipefail

ACCESSION_FILE=$1
RAW_DIR=${2%/}
CLEANED_DIR=${3%/}
THREADS=${THREADS:-8}
STEP1="$(cd "$(dirname "${BASH_SOURCE[0]}")/../01_download" && pwd)"

mkdir -p "$RAW_DIR"

while IFS= read -r accession || [ -n "$accession" ]; do
    [[ -z "$accession" || "$accession" =~ ^# ]] && continue
    accession=$(echo "$accession" | xargs)

    if ! bash "$STEP1/download_srr.sh" "$accession" "$RAW_DIR" "$THREADS"; then
        echo "download failed: $accession"
        continue
    fi
    # same fastp settings as the plastome reads
    bash "$STEP1/clean_reads.sh" "$RAW_DIR" "$THREADS" "$CLEANED_DIR" wgs
done < "$ACCESSION_FILE"
