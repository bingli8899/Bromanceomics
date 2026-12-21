#!/bin/bash
# Pick the most clock-like nuclear loci for BEAST with SortaDate (needs phyx).
# Usage: sortadate.sh <gene_tree_dir> <species_tree> <alignment_dir> <outgroup> <n_genes>
# Gene trees are <locus>_tree.treefile; alignments are <locus>.fasta.
# Set SORTADATE to the SortaDate src folder.

set -euo pipefail

GENE_TREES=$1
SPECIES_TREE=$2
ALN_DIR=$3
OUTGROUP=$4      # a taxon present in (nearly) all gene trees
N=${5:-100}
SORTADATE=${SORTADATE:-SortaDate/src}

mkdir -p rooted_gene_trees sortadate_results selected_genes

# root every gene tree; pxrr keeps the bootstrap values
for f in "$GENE_TREES"/*_tree.treefile; do
    [ -f "$f" ] || continue
    if ! grep -Eq "[(,]${OUTGROUP}[:),]" "$f"; then
        echo "Skipping $(basename "$f"): outgroup absent"
        continue
    fi
    name=$(basename "$f" _tree.treefile)
    pxrr -t "$f" -g "$OUTGROUP" > "rooted_gene_trees/${name}.tre.rr"
done
pxrr -t "$SPECIES_TREE" -g "$OUTGROUP" > species_tree.rr

# root-to-tip variance and tree length, then bipartition support against the species tree
python3 "$SORTADATE/get_var_length.py" rooted_gene_trees/ --flend .tre.rr --outf sortadate_results/var --outg "$OUTGROUP"
python3 "$SORTADATE/get_bp_genetrees.py" rooted_gene_trees/ species_tree.rr --flend .tre.rr --outf sortadate_results/bp
python3 "$SORTADATE/combine_results.py" sortadate_results/var sortadate_results/bp --outf sortadate_results/comb

# rank by bipartition support, then root-to-tip variance, then tree length
python3 "$SORTADATE/get_good_genes.py" sortadate_results/comb --max "$N" --order 3,1,2 --outf sortadate_results/gg_top${N}.txt

# copy the alignments of the selected loci
tail -n +2 sortadate_results/gg_top${N}.txt | cut -d' ' -f1 | while read tree; do
    cp "$ALN_DIR/${tree%.tre.rr}.fasta" selected_genes/
done
