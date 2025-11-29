#!/bin/bash
# Download SRR data using stdout piping to handle large files
# Usage: ./download_srr_stdout.sh <SRR_ID> <OUTPUT_DIR>

SRR_ID=$1
OUTPUT_DIR=$2

if [ -z "$SRR_ID" ] || [ -z "$OUTPUT_DIR" ]; then
    echo "Usage: $0 <SRR_ID> <OUTPUT_DIR>"
    exit 1
fi

mkdir -p "$OUTPUT_DIR"
TEMP_FILE="${OUTPUT_DIR}/${SRR_ID}_unsplit.fastq.gz"

echo "Downloading $SRR_ID to stdout and compressing..."
fasterq-dump "$SRR_ID" 2>/dev/null | gzip > "$TEMP_FILE"

if [ $? -ne 0 ]; then
    echo "ERROR: Failed to download $SRR_ID"
    rm -f "$TEMP_FILE"
    exit 1
fi

echo "Decompressing and splitting into paired-end files..."
gunzip -c "$TEMP_FILE" | awk '
    BEGIN { pair=0; r1_file="'$OUTPUT_DIR'/'$SRR_ID'_1.fastq"; r2_file="'$OUTPUT_DIR'/'$SRR_ID'_2.fastq" }
    {
        if (NR % 8 == 1) {
            pair++
            if (pair % 2 == 1) current_file = r1_file
            else current_file = r2_file
        }
        print >> current_file
    }
    END { print "Processed " pair/2 " read pairs" }
'

# Clean up compressed file
rm -f "$TEMP_FILE"

echo "Download and split completed for $SRR_ID"
ls -lh "${OUTPUT_DIR}/${SRR_ID}"*.fastq
