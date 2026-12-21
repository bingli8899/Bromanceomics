#!/bin/bash
# Clean raw reads with fastp: remove adapters and poly-G tails, drop reads < 100 bp.
# Usage: clean_reads.sh <INPUT_DIR> <THREADS> <OUTPUT_DIR> <wgs|tc>
# Raw fastq files are deleted after cleaning to save space.
set -euo pipefail

INPUT_DIR=$1
THREADS=$2
OUTPUT_DIR=$3
DATA_TYPE=$(echo "$4" | tr '[:upper:]' '[:lower:]')

case "$DATA_TYPE" in
    wgs) ;;
    tc|targetcapture) DATA_TYPE=tc ;;
    *) echo "Unknown data type '$4'. Use wgs or tc."; exit 1 ;;
esac

CLEANED_DIR="${OUTPUT_DIR}/${DATA_TYPE}_cleaned_rawreads"
FASTP_DIR="${OUTPUT_DIR}/${DATA_TYPE}_fastp_intermediate"
mkdir -p "$CLEANED_DIR" "$FASTP_DIR"

for file in "$INPUT_DIR"/*_1.fastq
do
    [ -f "$file" ] || { echo "No *_1.fastq files in $INPUT_DIR"; break; }
    name=$(basename "$file" _1.fastq)

    fastp -i "${INPUT_DIR}/${name}_1.fastq" -o "${CLEANED_DIR}/${name}_${DATA_TYPE}_cleaned_1.fastq.gz" \
          -I "${INPUT_DIR}/${name}_2.fastq" -O "${CLEANED_DIR}/${name}_${DATA_TYPE}_cleaned_2.fastq.gz" \
          --detect_adapter_for_pe \
          --trim_poly_g --length_required 100 --thread "$THREADS" \
          -h "${FASTP_DIR}/${name}_fastp.html" -j "${FASTP_DIR}/${name}_fastp.json"

    rm -f "${INPUT_DIR}/${name}_1.fastq" "${INPUT_DIR}/${name}_2.fastq"
done
