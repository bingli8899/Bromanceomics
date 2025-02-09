#!/bin/bash
# Scripts to clean up Raw Reads 

INPUT_DIR=$1 
THREADS=$2 
OUTPUT_DIR=$3
DATA_TYPE=$4

CLEANED_DIR="${OUTPUT_DIR}/cleaned_rawreads"
FASTQC_DIR="${OUTPUT_DIR}/fastqc"
MULTIQC_DIR="${OUTPUT_DIR}/multiqc"
FASTP_INTER_DIR="${OUTPUT_DIR}/fastp_intermediate" 

mkdir -p "$CLEANED_DIR" "$FASTQC_DIR" "$MULTIQC_DIR" "$FASTP_INTER_DIR"

if [ "$DATA_TYPE" = "WGS" ]; then
    echo "Running fastp on WGS dataset..." 
    for file in "$INPUT_DIR"/*R1.fastq.gz
    do
        name=$(basename "$file" _R1.fastq.gz)
        echo "Running fastp on $name"
        forward="${name}_R1.fastq.gz"
        reverse="${name}_R2.fastq.gz"

        ./executables/fastp -i "$INPUT_DIR/$forward" -o "$CLEANED_DIR/${name}_wgs_cleaned_R1.fastq.gz" \
              -I "$INPUT_DIR/$reverse" -O "$CLEANED_DIR/${name}_wgs_cleaned_R2.fastq.gz" \
              -z 4 --adapter_sequence=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
              --adapter_sequence_r2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT -q 20 \
              --trim_poly_g --length_required 100 --thread "$THREADS"

        mv fastp.html "${FASTP_INTER_DIR}/${name}_fastp.html" 
        mv fastp.json "${FASTP_INTER_DIR}/${name}_fastp.json"
    done 

    fastqc "${CLEANED_DIR}"/*.fastq.gz -t "$THREADS" -o "$FASTQC_DIR" 
    multiqc "$FASTQC_DIR" -o "$MULTIQC_DIR" 
    echo "Oyay! Outputs are in $OUTPUT_DIR."

elif [ "$DATA_TYPE" = "TargetCapture" ]; then
    echo "Running fastp on Target Capture dataset..." 
    for file in "$INPUT_DIR"/*R1.fastq.gz
    do
        name=$(basename "$file" _R1.fastq.gz)
        echo "Running fastp on $name"
        forward="${name}_R1.fastq.gz"
        reverse="${name}_R2.fastq.gz"

        ./executables/fastp -i "$INPUT_DIR/$forward" -o "$CLEANED_DIR/${name}_tc_cleaned_R1.fastq.gz" \
              -I "$INPUT_DIR/$reverse" -O "$CLEANED_DIR/${name}_tc_cleaned_R2.fastq.gz" \
              -z 4 --adapter_sequence=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
              --adapter_sequence_r2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT -q 20 \
              --trim_poly_g --length_required 100 --thread "$THREADS"

        mv fastp.html "${FASTP_INTER_DIR}/${name}_fastp.html" 
        mv fastp.json "${FASTP_INTER_DIR}/${name}_fastp.json"
    done 

    fastqc "${CLEANED_DIR}"/*.fastq.gz -t "$THREADS" -o "$FASTQC_DIR" 
    multiqc "$FASTQC_DIR" -o "$MULTIQC_DIR" 
    echo "Oyay! Outputs are in $OUTPUT_DIR."
else
    echo "OH NO! Unknown DATA_TYPE '$DATA_TYPE'. Use 'WGS' or 'TargetCapture'."
    exit 1
fi

