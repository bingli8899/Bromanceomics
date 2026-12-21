
library(ape)
library(phytools)

source("scripts/09_figures/utilities.R")
dir.create("figures", showWarnings = FALSE)

# Read trees
# genus and subfamily trees come from 05_phylogeny/collapse_to_genus.py
sp_tree <- read.tree("data/trees/plastome_ml_unpartitioned.treefile")
sp_tree <- root(sp_tree, outgroup = c("Typha_domingensis", "Typha_latifolia"), resolve.root = TRUE)
genus_tree <- read.tree("data/trees/plastome_ml_genus.nwk")
subfamily_tree <- read.tree("data/trees/plastome_ml_subfamily.nwk")

# Read and clean the tree
genus_tree <- clean_tree_node_labels(genus_tree)
genus_tree$node.label
valid_support <- !is.na(genus_tree$node.label)
cat("Removing", sum(!valid_support), "nodes with NA support\n")
 
subfamily_tree <- clean_tree_node_labels(subfamily_tree)
subfamily_tree$node.label

sp_tree$node.label

# species tree

pdf("figures/sp_tree_support_continuous_557sp.pdf", width=12, height=80)
plot_tree_with_support_continuous(sp_tree, cols = c("white", "red"))
dev.off()

pdf("figures/sp_tree_support_discrete_557sp.pdf", width=20, height=70)
plot_tree_with_support_discrete(sp_tree)
dev.off()

pdf("figures/sp_tree_node_labels_557sp.pdf", width=12, height=80)
plotTree(ladderize(sp_tree, right = TRUE), fsize = 0.5)
nodelabels(as.numeric(sp_tree$node.label), cex = 0.4)
dev.off()

# genus tree

pdf("figures/genus_tree_support_continuous.pdf", width=12, height=30)
plot_tree_with_support_continuous(genus_tree, cols = c("white", "red"))
dev.off()

pdf("figures/genus_tree_support_discrete.pdf", width=12, height=30)
suppressWarnings(plot_tree_with_support_discrete(genus_tree))
dev.off()

pdf("figures/genus_tree_node_labels.pdf", width=12, height=30)
plotTree(ladderize(genus_tree, right = TRUE), fsize = 0.8)
nodelabels(as.numeric(genus_tree$node.label), cex = 0.6)
dev.off()

# subfamily tree

pdf("figures/subfamily_tree_support_continuous.pdf", width=10, height=8)
plot_tree_with_support_continuous(subfamily_tree, cols = c("white", "red"))
dev.off()

pdf("figures/subfamily_tree_support_discrete.pdf", width=10, height=8)
plot_tree_with_support_discrete(subfamily_tree)
dev.off()

pdf("figures/subfamily_tree_node_labels.pdf", width=10, height=8)
plotTree(ladderize(subfamily_tree, right = TRUE), fsize = 1.0)
nodelabels(as.numeric(subfamily_tree$node.label), cex = 0.8)
dev.off()
