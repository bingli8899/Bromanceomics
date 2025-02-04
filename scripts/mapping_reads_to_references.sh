#!/bin/bash

while [[ "$#" -gt 0 ]]; do
    case $1 in
        --reference)
            REFERENCE="$2"
            shift 2
            ;;
        --assembled_reads)
            ASSEMBLED="$2"
            shift 2
            ;;
        --output_prefix)
            OUTPUT_PREFIX="$2"
            shift 2
            ;;
        --consensus_type)
            CONSENSUS_TYPE="$2"  # Options: majority or strict
            shift 2
            ;;
        *)
            echo "Unknown parameter: $1"
            exit 1
            ;;
    esac
done

bwa index $REFERENCE
samtools faidx $REFERENCE

bwa mem -t 4 $REFERENCE $ASSEMBLED > ${OUTPUT_PREFIX}.sam # map reads to reference 

samtools view -bS ${OUTPUT_PREFIX}.sam | samtools sort -o ${OUTPUT_PREFIX}.sorted.bam 
samtools index ${OUTPUT_PREFIX}.sorted.bam # Convert SAM to BAM, sort, and index 

# # Identify high mismatch regions at sequence ends
# python detect_mismatches.py ${OUTPUT_PREFIX}.sorted.bam $REFERENCE > mismatches.txt

# # Trim sequences based on mismatch results
# python trim_sequences.py ${OUTPUT_PREFIX}.sorted.bam mismatches.txt > ${OUTPUT_PREFIX}.trimmed.bam
# samtools index ${OUTPUT_PREFIX}.trimmed.bam

# Determine coverage and generate consensus sequence
if [ "$CONSENSUS_TYPE" == "majority" ]; then
     bcftools mpileup -Ou -f $REFERENCE ${OUTPUT_PREFIX}.trimmed.bam | \
     bcftools call -Ou -c | bcftools norm -f $REFERENCE -o ${OUTPUT_PREFIX}.vcf
     bcftools consensus -f $REFERENCE -o ${OUTPUT_PREFIX}.fasta ${OUTPUT_PREFIX}.vcf
elif ["$CONSENSUS_TYPE" == "majority"]; then
     bcftools mpileup -Ou -f $REFERENCE ${OUTPUT_PREFIX}.trimmed.bam | \
     bcftools call -Ou -mv | bcftools norm -f $REFERENCE -o ${OUTPUT_PREFIX}.vcf
     bcftools consensus -f $REFERENCE -o ${OUTPUT_PREFIX}.fasta ${OUTPUT_PREFIX}.vcf
fi
# Replace missing data with 'N' or '--'
# sed -i 's/[.]/N/g' ${OUTPUT_PREFIX}.fasta