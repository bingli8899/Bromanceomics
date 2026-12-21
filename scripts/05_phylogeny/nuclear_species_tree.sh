#!/bin/bash
# Nuclear species trees: weighted ASTRAL, partitioned concatenated ML, and gene/site
# concordance factors on the ML tree.
# Usage: nuclear_species_tree.sh <folder with trimmed alignments> <gene_trees.treefile> <out_dir>
# Needs AMAS.py, iqtree2 and wastral (ASTER) in PATH.

ALN_DIR=$(realpath "$1")
GENE_TREES=$(realpath "$2")
OUT=$3
mkdir -p "$OUT" && cd "$OUT"

# coalescent species tree; wASTRAL weights gene trees by branch length and support.
# The original command, ASTER version and weighting options were not recorded; this call
# uses the program defaults.
wastral -i "$GENE_TREES" -o nuclear_wastral.tre

# concatenate the loci, one partition per locus
AMAS.py concat -i "$ALN_DIR"/*.fasta -f fasta -d dna -u fasta \
    -t nuclear_concatenated.fasta -p partitions.txt

# IQ-TREE reads the partition file in nexus format
{
    echo "#nexus"
    echo "begin sets;"
    sed 's/^/  charset /; s/$/;/' partitions.txt
    echo "end;"
} > partitions.nex

iqtree2 -s nuclear_concatenated.fasta -p partitions.nex -m MFP+MERGE -B 1000 -bnni -T AUTO

# gene and site concordance factors
iqtree2 -t partitions.nex.treefile --gcf "$GENE_TREES" -p "$ALN_DIR" --scf 100 \
    --prefix gcf_scf -T 20
