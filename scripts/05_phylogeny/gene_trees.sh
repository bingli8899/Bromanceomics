#!/bin/bash
# One ML tree per locus with IQ-TREE (ModelFinder, 1000 UFBoot with -bnni).
# Usage: gene_trees.sh <folder with trimmed alignments> [jobs] [threads per job]
# Loci with fewer than 4 sequences are skipped. Output is written next to each alignment.

INPUT_FOLDER="$1"
MAX_JOBS=${2:-10}
CORES_PER_JOB=${3:-2}

for fasta_file in "$INPUT_FOLDER"/*.fasta; do
    name=$(basename "$fasta_file" .fasta)
    if [ "$(grep -c "^>" "$fasta_file")" -lt 4 ]; then
        echo "skipped $name (fewer than 4 sequences)"
        continue
    fi

    while [ "$(jobs -r -p | wc -l)" -ge "$MAX_JOBS" ]; do
        sleep 1
    done

    iqtree2 -s "$fasta_file" -B 1000 -bnni -m MFP -T "$CORES_PER_JOB" \
        -pre "$INPUT_FOLDER/${name}_tree" > /dev/null 2>&1 || echo "failed: $name" &
done
wait

cat "$INPUT_FOLDER"/*_tree.treefile > "$INPUT_FOLDER/gene_trees.treefile"
