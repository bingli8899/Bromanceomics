#!/bin/bash
# Scripts to clean up Raw Reads 

INPUT_DIR=$1 
THREADS=$2 
OUTPUT_DIR=$3
DATA_TYPE=$4

export PATH=$PATH:~/private/software

if [ "$DATA_TYPE" = "WGS" ] || [ "$DATA_TYPE" = "wgs" ]; then

    CLEANED_DIR="${OUTPUT_DIR}/wgs_cleaned_rawreads"
    FASTP_INTER_DIR="${OUTPUT_DIR}/wgs_fastp_intermediate" 

    mkdir -p "$CLEANED_DIR" "$FASTP_INTER_DIR"

    echo "Running fastp on WGS dataset..." 
    for file in "$INPUT_DIR"/*_1.fastq
    do
        # Skip if no files match the pattern
        if [ ! -f "$file" ]; then
            echo "No *_1.fastq files found in $INPUT_DIR. Skipping fastp processing."
            break
        fi
        
        name=$(basename "$file" _1.fastq)
        echo "Running fastp on $name"
        forward="${name}_1.fastq"
        reverse="${name}_2.fastq"

        fastp -i "${INPUT_DIR}/${forward}" -o "${CLEANED_DIR}/${name}_wgs_cleaned_1.fastq.gz" \
              -I "${INPUT_DIR}/${reverse}" -O "${CLEANED_DIR}/${name}_wgs_cleaned_2.fastq.gz" \
              --detect_adapter_for_pe \
              --trim_poly_g --length_required 100 --thread "$THREADS" \
              -h "${FASTP_INTER_DIR}/${name}_fastp.html" -j "${FASTP_INTER_DIR}/${name}_fastp.json"

        rm -f "${INPUT_DIR}/${name}_1.fastq" "${INPUT_DIR}/${name}_2.fastq"
        echo "fastp completed for $name"
    done 

elif [ "$DATA_TYPE" = "TargetCapture" ] || [ "$DATA_TYPE" = "tc" ]; then
    echo "Running fastp on Target Capture dataset..." 

    CLEANED_DIR="${OUTPUT_DIR}/tc_cleaned_rawreads"
    FASTP_INTER_DIR="${OUTPUT_DIR}/tc_fastp_intermediate" 

    mkdir -p "$CLEANED_DIR" "$FASTP_INTER_DIR" 

    for file in "$INPUT_DIR"/*_1.fastq
    do
        # Skip if no files match the pattern
        if [ ! -f "$file" ]; then
            echo "No *_1.fastq files found in $INPUT_DIR. Skipping fastp processing."
            break
        fi
        
        name=$(basename "$file" _1.fastq)
        echo "Running fastp on $name"
        forward="${name}_1.fastq"
        reverse="${name}_2.fastq"

        fastp -i "${INPUT_DIR}/${forward}" -o "${CLEANED_DIR}/${name}_tc_cleaned_1.fastq.gz" \
              -I "${INPUT_DIR}/${reverse}" -O "${CLEANED_DIR}/${name}_tc_cleaned_2.fastq.gz" \
              --detect_adapter_for_pe \
              --trim_poly_g --length_required 100 --thread "$THREADS" \
              -h "${FASTP_INTER_DIR}/${name}_fastp.html" -j "${FASTP_INTER_DIR}/${name}_fastp.json"

        rm -f "${INPUT_DIR}/${name}_1.fastq" "${INPUT_DIR}/${name}_2.fastq"
        echo "fastp completed for $name"
    done

else
    echo "OH NO! Unknown DATA_TYPE '$DATA_TYPE'. Use 'WGS' or 'TargetCapture'."
    exit 1
fi

