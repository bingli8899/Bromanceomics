#!/bin/bash
# Reference-based plastome assembly for one sample.
# Usage: assemble_plastome.sh <REF.fasta> <READ_DIR> <READ_PREFIX> <OUT_DIR> <THREADS> <MIN_COVERAGE>
# Expects <READ_DIR>/<READ_PREFIX>_cleaned_{1,2}.fastq.gz (output of clean_reads.sh).
set -euo pipefail

REF=$1
INPUT_DIR=$2
READ_PREFIX=$3
OUT_DIR=$4
THREADS=$5
COVERAGE_LIMIT=$6

BAM_DIR="$OUT_DIR/bam"
VCF_DIR="$OUT_DIR/vcf"
STATS_DIR="$OUT_DIR/stats"
mkdir -p "$BAM_DIR" "$VCF_DIR" "$STATS_DIR"

bwa index "$REF"
samtools faidx "$REF"

R1="${INPUT_DIR}/${READ_PREFIX}_cleaned_1.fastq.gz"
R2="${INPUT_DIR}/${READ_PREFIX}_cleaned_2.fastq.gz"

FINAL_BAM="${BAM_DIR}/${READ_PREFIX}.plastome.rmdup.bam"
VCF_NORM="${VCF_DIR}/${READ_PREFIX}.vcf.norm.gz"

echo "Processing sample: $READ_PREFIX"

# map reads to the reference
bwa mem -t $THREADS "$REF" "$R1" "$R2" > "${READ_PREFIX}.sam"
samtools view -@ $THREADS -S -b "${READ_PREFIX}.sam" > "${READ_PREFIX}.bam"
samtools sort -@ $THREADS "${READ_PREFIX}.bam" -o "${READ_PREFIX}.sorted.bam"
samtools index -@ $THREADS "${READ_PREFIX}.sorted.bam"

# remove PCR duplicates (samtools >= 1.15)
samtools sort -n -@ $THREADS "${READ_PREFIX}.bam" -o "${READ_PREFIX}.sortedn.bam"
samtools fixmate -m -@ $THREADS "${READ_PREFIX}.sortedn.bam" "${READ_PREFIX}.fixmate.bam"
samtools sort -@ $THREADS "${READ_PREFIX}.fixmate.bam" -o "${READ_PREFIX}.positionsorted.bam"
samtools markdup -r -@ $THREADS "${READ_PREFIX}.positionsorted.bam" "$FINAL_BAM"
samtools index -@ $THREADS "$FINAL_BAM"

# mapping and coverage stats before and after duplicate removal,
# to check that markdup does not throw away too much data
samtools flagstat -@ $THREADS "$FINAL_BAM" > "$STATS_DIR/${READ_PREFIX}.rmdup.mappingstats.txt"
samtools depth -@ $THREADS -a "${READ_PREFIX}.sorted.bam" > "$STATS_DIR/${READ_PREFIX}_beforePCRremoval.depth.txt"
samtools coverage "${READ_PREFIX}.sorted.bam" > "$STATS_DIR/${READ_PREFIX}_beforePCRremoval.coverage.txt"
samtools depth -@ $THREADS -a "$FINAL_BAM" > "$STATS_DIR/${READ_PREFIX}_afterPCRremoval.depth.txt"
samtools coverage "$FINAL_BAM" > "$STATS_DIR/${READ_PREFIX}_afterPCRremoval.coverage.txt"

# sites below the coverage limit are masked with N in the consensus
awk -v cov="$COVERAGE_LIMIT" '$3 < cov { print $1"\t"($2-1)"\t"$2 }' \
    "$STATS_DIR/${READ_PREFIX}_afterPCRremoval.depth.txt" > "${READ_PREFIX}.lowcov.bed"

# call variants as haploid and normalize against the reference
bcftools mpileup --threads $THREADS -d 5000 -f "$REF" "$FINAL_BAM" -Ou | \
bcftools call --threads $THREADS -mv -Ou --ploidy 1 | \
bcftools norm --threads $THREADS -f "$REF" -Oz -o "$VCF_NORM"
bcftools index --threads $THREADS "$VCF_NORM"

bcftools consensus -f "$REF" -m "${READ_PREFIX}.lowcov.bed" "$VCF_NORM" > "$OUT_DIR/${READ_PREFIX}_plastome.fasta"

# intermediate files are large
rm -f "${READ_PREFIX}".sam "${READ_PREFIX}".*bam "${READ_PREFIX}".*bam.bai "${READ_PREFIX}.lowcov.bed"
