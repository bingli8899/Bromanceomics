#!/bin/bash
# Script to download SRR sequences from SRA, clean reads, and remove raw files
# Usage: ./nuclear_downloading_cleaning.sh <accession_file> <output_folder> [cleaned_output_folder]
export PATH=~/private/software/sratoolkit.3.2.1-ubuntu64/bin:$PATH  

if [ $# -lt 2 ]; then
    echo "Usage: $0 <accession_file> <output_folder> [cleaned_output_folder]"
    echo "Example: $0 nuclear_accession_list.txt /nobackup2/bingl/raw_reads /nobackup2/bingl/cleaned_reads"
    exit 1
fi

ACCESSION_FILE=$1
OUTPUT_FOLDER=$2
CLEANED_OUTPUT_FOLDER=${3:-}  # Optional third parameter
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PARENT_DIR="$(dirname "$SCRIPT_DIR")"
# Remove trailing slashes from paths
OUTPUT_FOLDER="${OUTPUT_FOLDER%/}"
DOWNLOAD_DIR="${OUTPUT_FOLDER}"
NUCLEAR_DIR="${PARENT_DIR}/nuclear"
THREADS=${THREADS:-8}
DATA_TYPE="WGS"

export PATH=$PATH:~/private/software

# Create necessary directories
mkdir -p "$DOWNLOAD_DIR"

echo "Starting download and cleaning process..."
echo "Using accession file: $ACCESSION_FILE"
echo "Download directory: $DOWNLOAD_DIR"
echo "Nuclear directory: $NUCLEAR_DIR"

# Loop through each accession in the file
while IFS= read -r accession || [ -n "$accession" ]; do
    # Skip empty lines and comments
    [[ -z "$accession" || "$accession" =~ ^# ]] && continue
    
    # Trim whitespace
    accession=$(echo "$accession" | xargs)
    
    echo ""
    echo "======================================"
    echo "Processing: $accession"
    echo "======================================"
    
    # Download from SRA using fasterq-dump with explicit temp directory to avoid home dir limits
    echo "Downloading $accession from SRA..."
    TEMP_DIR="/nobackup2/bingl/srr_tmp/${accession}_tmp"
    mkdir -p "$TEMP_DIR"
    fasterq-dump "$accession" \
        --outdir "$DOWNLOAD_DIR" \
        --temp "$TEMP_DIR" \
        --split-files \
        --force \
        --threads "$THREADS" 2>&1
    
    DOWNLOAD_STATUS=$?
    rm -rf "$TEMP_DIR"
    
    if [ $DOWNLOAD_STATUS -ne 0 ]; then
        echo "ERROR: Failed to download $accession. Skipping..."
        continue
    fi
    
    echo "Download completed for $accession"
    
    # Clean the downloaded reads
    echo "Cleaning reads for $accession..."
    if [ -n "$CLEANED_OUTPUT_FOLDER" ]; then
        bash "$SCRIPT_DIR/RawReads_cleaning.sh" "$DOWNLOAD_DIR" "$THREADS" "$CLEANED_OUTPUT_FOLDER" "$DATA_TYPE"
    else
        bash "$SCRIPT_DIR/RawReads_cleaning.sh" "$DOWNLOAD_DIR" "$THREADS" "$NUCLEAR_DIR" "$DATA_TYPE"
    fi
    
    if [ $? -ne 0 ]; then
        echo "ERROR: Failed to clean reads for $accession"
        continue
    fi
    
    echo "Cleaning completed for $accession"
    
    # Remove raw fastq files to save space
    echo "Removing raw reads for $accession..."
    rm -f "$DOWNLOAD_DIR/${accession}_1.fastq"
    rm -f "$DOWNLOAD_DIR/${accession}_2.fastq"
    
    # Clean up fasterq temporary directory if it exists
    rm -rf "${NUCLEAR_DIR}/fasterq.tmp"*
    
    echo "Completed processing $accession"
    
done < "$ACCESSION_FILE"

echo ""
echo "======================================"
echo "Download and cleaning process completed!"
echo "======================================"
if [ -n "$CLEANED_OUTPUT_FOLDER" ]; then
    echo "Cleaned reads are stored in: ${CLEANED_OUTPUT_FOLDER}/wgs_cleaned_rawreads"
else
    echo "Cleaned reads are stored in: ${NUCLEAR_DIR}/wgs_cleaned_rawreads"
fi
