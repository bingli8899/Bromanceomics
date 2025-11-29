# Load the required library
library(phytools)

# Load the phylogenetic tree from the file
phylo_tree <- read.tree(file="/nobackup/bingl/PlastomeGenomeAss/notebooks/pruned_tree.newick")

# Plot the tree as a fan cladogram
fanCladogram(phylo_tree, lwd=1, ftype="i", fsize=0.3)