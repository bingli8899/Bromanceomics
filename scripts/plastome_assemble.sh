#!/bin/bash
set -euo pipefail # stop if any steps fail

# Reference and directories
REF=$1  
INPUT_DIR=$2
READ_PREFIX=$3
OUT_DIR=$4
THREADS=$5
COVERAGE_LIMIT=$6

BAM_DIR="$OUT_DIR/bam"
VCF_DIR="$OUT_DIR/vcf"
STATS_DIR="$OUT_DIR/stats"

# Create necessary output directories
mkdir -p "$BAM_DIR" "$VCF_DIR" "$STATS_DIR"

# Index reference 
bwa index "$REF"
samtools faidx "$REF"

# R1="${INPUT_DIR}/${READ_PREFIX}_cleaned_R1.fastq.gz"
# R2="${INPUT_DIR}/${READ_PREFIX}_cleaned_R2.fastq.gz"
R1="${INPUT_DIR}/${READ_PREFIX}_cleaned_1.fastq.gz"
R2="${INPUT_DIR}/${READ_PREFIX}_cleaned_2.fastq.gz"

FINAL_BAM="${BAM_DIR}/${READ_PREFIX}.plastome.rmdup.bam" 
VCF_GZ="${VCF_DIR}/${READ_PREFIX}.vcf.gz"
VCF_NORM="${VCF_DIR}/${READ_PREFIX}.vcf.norm.gz"

echo "Processing sample: $READ_PREFIX"

bwa mem -t $THREADS "$REF" "$R1" "$R2" > "${READ_PREFIX}.sam" # align reads to index
samtools view -@ $THREADS -S -b "${READ_PREFIX}.sam" > "${READ_PREFIX}.bam" # convert sam to bam
samtools sort -@ $THREADS "${READ_PREFIX}.bam" -o "${READ_PREFIX}.sorted.bam" # sort the reads
samtools index -@ $THREADS "${READ_PREFIX}.sorted.bam"

# Remove duplicates using Samtools <1.15 
# samtools sort -n -@ $THREADS "${BASENAME}.bam" -o "${BASENAME}.sortedn.bam"
# samtools fixmate "${BASENAME}.sortedn.bam" "${BASENAME}.fixmate.bam"
# samtools rmdup "${BASENAME}.fixmate.bam" "${BASENAME}.rmdup.bam"
# samtools sort "${BASENAME}.rmdup.bam" -o "${BASENAME}.rmdup.sorted.bam"
# samtools index "${BASENAME}.rmdup.sorted.bam"


# Remove duplicates using samtools markdup with Samtools 1.15 or later
# Note: samtools markdup requires the input to be sorted by name first, then by position
# The output will be a sorted bam file with duplicates removed
# The final bam file will be named as ${BASENAME}.plastome.rmdup.bam
# The intermediate files will be cleaned up at the end of the script
samtools sort -n -@ $THREADS "${READ_PREFIX}.bam" -o "${READ_PREFIX}.sortedn.bam"
samtools fixmate -m -@ $THREADS "${READ_PREFIX}.sortedn.bam" "${READ_PREFIX}.fixmate.bam"
samtools sort -@ $THREADS "${READ_PREFIX}.fixmate.bam" -o "${READ_PREFIX}.positionsorted.bam"
# samtools markdup -@ $THREADS "${BASENAME}.positionsorted.bam" "$FINAL_BAM"
samtools markdup -r -@ $THREADS "${READ_PREFIX}.positionsorted.bam" "$FINAL_BAM"
samtools index -@ $THREADS "$FINAL_BAM"

# Generate summary stats
samtools flagstat -@ $THREADS "$FINAL_BAM" > "$STATS_DIR/${READ_PREFIX}.rmdup.mappingstats.txt"

# generate summary stats before removing duplication
samtools depth -@ $THREADS -a "${READ_PREFIX}.sorted.bam" > "$STATS_DIR/${READ_PREFIX}_beforePCRremoval.depth.txt"
samtools coverage "${READ_PREFIX}.sorted.bam" > "$STATS_DIR/${READ_PREFIX}_beforePCRremoval.coverage.txt"

# summarize depth & coverage information after removing duplication
samtools depth -@ $THREADS -a "$FINAL_BAM" > "$STATS_DIR/${READ_PREFIX}_afterPCRremoval.depth.txt" # This gaves per-base coverage
samtools coverage "$FINAL_BAM" > "$STATS_DIR/${READ_PREFIX}_afterPCRremoval.coverage.txt" # This gives overall coverage
# The summary files should be examined to check if the removal of PCR duplicate would throw away too much data 

# Using the after PCR duplication bam to create a mask file,
# this could be changed to beforePCRremoval.depth.txt if to use the before PCR removal depth
awk -v cov="$COVERAGE_LIMIT" '$3 < cov { print $1"\t"($2-1)"\t"$2 }' "$STATS_DIR/${READ_PREFIX}_afterPCRremoval.depth.txt" > "${READ_PREFIX}.lowcov.bed"

# Create VCF file
# Note: bcftools mpileup assumes diploids, so we set --ploidy 2
# The output will be a gzipped VCF file named as ${BASENAME}.vcf.gz
# The intermediate files will be cleaned up at the end of the script
# bcftools mpileup assumes diploids 
bcftools mpileup --threads $THREADS -d 5000 -f "$REF" "$FINAL_BAM" -Ou | \
bcftools call --threads $THREADS -mv -Ou --ploidy 1 | \
bcftools norm --threads $THREADS -f "$REF" -Oz -o "$VCF_NORM"
bcftools index --threads $THREADS "$VCF_NORM"

# Generate consensus
bcftools consensus -f "$REF" -m "${READ_PREFIX}.lowcov.bed" "$VCF_NORM" > "$OUT_DIR/${READ_PREFIX}_plastome.fasta"

# Clean intermediate files so that I have enough storage space 
rm -f *sam *bam *.bed *.bai 
rm -f "${VCF_DIR}/*.norm.gz" "${VCF_DIR}/*.csi" 
rm -f "${BAM_DIR}/*.rmdup.bam" "${BAM_DIR}/*.rmdup.bam.bai"

