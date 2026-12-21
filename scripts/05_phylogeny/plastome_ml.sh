#!/bin/bash
# Unpartitioned and exon/spacer-partitioned ML trees for the plastome alignment.
# Usage: plastome_ml.sh <alignment.fasta> <partitions.txt> <out_dir> [threads]

ALN=$1
PART=$2
OUT=$3
THREADS=${4:-50}
SEED=12345

mkdir -p "$OUT/unpartitioned" "$OUT/partitioned"

# single model chosen by ModelFinder
iqtree2 -s "$ALN" -m MFP -B 1000 -bnni -T $THREADS -seed $SEED \
    --prefix "$OUT/unpartitioned/unpart"

# one model per partition
iqtree2 -s "$ALN" -p "$PART" -m MFP -B 1000 -bnni -T $THREADS -seed $SEED \
    --prefix "$OUT/partitioned/exon_spacer"
