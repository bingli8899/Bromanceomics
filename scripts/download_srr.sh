# Download SRR data (one specific SRR at a time)

#!/bin/bash
# Usage: ./download_srr.sh <SRR_ID> <OUTPUT_DIR>

# The below path should be set to where the SRA Toolkit is installed 


SRR_ID=$1
OUTPUT_DIR=$2
THREADS=$3

prefetch "$SRR_ID" -O "$OUTPUT_DIR" 
fasterq-dump --split-files --threads "$THREADS" "$OUTPUT_DIR/$SRR_ID" -O "$OUTPUT_DIR" 
rm -rf "$OUTPUT_DIR/$SRR_ID"