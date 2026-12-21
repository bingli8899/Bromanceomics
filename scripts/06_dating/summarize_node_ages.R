# Crown and stem ages (posterior mean and 95% HPD) of Bromeliaceae, its subfamilies and other
# clades in the plastome and nuclear birth-death MCC trees; the source of Table 2.
# Run from the repository root after scripts/09_figures/plot_plastome_chronogram.R, which writes
# data/trees/plastome_beast_mcc_renamed.nexus.
# Writes figures/node_age_summaries_nuclear.csv and figures/node_age_summaries_plastome.csv.
# Each clade is the most recent common ancestor of a pair of tips; its stem is the parent node.
library(ape)
library(treeio)
library(dplyr)

# Define a function to get node age summary
get_node_age_summary <- function(taxa1, taxa2, beast_tree) {
  # Get node info from the BEAST tree
  node_info <- beast_tree@data
  phylo_tree <- beast_tree@phylo
  
  # Check that both taxa exist in the tree before calling getMRCA
  missing_taxa <- c(taxa1, taxa2)[!c(taxa1, taxa2) %in% phylo_tree$tip.label]
  if (length(missing_taxa) > 0) {
    warning(paste("Taxa not found in tree:", paste(missing_taxa, collapse = ", ")))
    return(NULL)
  }

  # Find the Most Recent Common Ancestor (MRCA) - Crown Node
  crown_node <- getMRCA(phylo_tree, c(taxa1, taxa2))
  
  if (is.null(crown_node) || is.na(crown_node)) {
    warning(paste("MRCA not found for taxa:", taxa1, "and", taxa2))
    return(NULL)
  }
  
  # Find the parent of the MRCA - Stem Node
  parent_edge_row <- which(phylo_tree$edge[, 2] == crown_node)
  if (length(parent_edge_row) == 0) {
    # This happens if the crown_node is the root of the tree
    stem_node <- NA
    stem_age <- NA
    stem_hpd <- c(NA, NA)
  } else {
    stem_node <- phylo_tree$edge[parent_edge_row, 1]
    stem_age <- node_info$height[node_info$node == stem_node]
    stem_hpd <- node_info$height_0.95_HPD[node_info$node == stem_node][[1]]
  }
  
  # Extract crown node age and HPD
  crown_age <- node_info$height[node_info$node == crown_node]
  crown_hpd <- node_info$height_0.95_HPD[node_info$node == crown_node][[1]]
  
  # Create a summary data frame
  summary_df <- data.frame(
    Taxa1 = taxa1,
    Taxa2 = taxa2,
    Crown_Node = crown_node,
    Crown_Age = round(crown_age, 2),
    Crown_HPD_Lower = round(crown_hpd[1], 2),
    Crown_HPD_Upper = round(crown_hpd[2], 2),
    Stem_Node = stem_node,
    Stem_Age = round(stem_age, 2),
    Stem_HPD_Lower = round(stem_hpd[1], 2),
    Stem_HPD_Upper = round(stem_hpd[2], 2)
  )
  
  return(summary_df)
}

# --- Example Usage ---
#
# # 1. Load BEAST tree and other necessary data
source("scripts/09_figures/utilities.R")
dir.create("figures", showWarnings = FALSE)
# 
nuclear_beast_tree_bd_path <- "data/trees/nuclear_beast_mcc.tree"
beast_tree_bd <- read.beast(nuclear_beast_tree_bd_path)

df_species <- read.csv("data/accessions/nuclear_samples.csv", sep = ",")
beast_tree_bd@phylo <- process_tree_tips_nuclear(beast_tree_bd@phylo, df_species)
beast_tree_bd@phylo$tip.label <- gsub("'", "", beast_tree_bd@phylo$tip.label)

beast_tree_bd@phylo$tip.label 

# # 2. Define the pairs of taxa you want to analyze
taxa_pairs_nuclear <- list(
  c("Typha latifolia", "Typha domingensis"), 
  c("Brocchinia micrantha", "Brocchinia paniculata"), # Brocchinoideae subfamily
  c("Lindmania longipes", "Hechtia lundelliorum"), # Linmanioideae --> the node age is the crown age since there is only one taxon in the subfamily, so the stem node is the root of the tree 
  c("Hechtia carlsoniae", "Hechtia lundelliorum"), # Hechtioideae subfamily
  c("Navia saxicola", "Navia splendens"), # Navioideae subfamily
  c("Catopsis floribunda", "Tillandsia fasciculata"), # Tillandsioideae subfamily
  c("Puya macropoda", "Puya ramondii"), # Puyoideae subfamily
  c("Aechmea fasciata", "Ananas comosus var. bracteatus"), # Bromelioideae subfamily
  # core Bromelioideae: only Aechmea fasciata represents it here, so the crown is not
  # estimable. Its sister on this tree is Acanthostachys, which sits in the Cryptanthoid
  # clade that is sister to core Bromelioideae on the plastome tree - so the *crown* age
  # reported for this pair is the core Bromelioideae STEM age. Ignore the Stem_* columns.
  c("Aechmea fasciata", "Acanthostachys pitcairnioides"),
  c("Dyckia remotiflora", "Fosterella spectabilis"), # Pitcairnioideae subfamily 
  c("Brocchinia micrantha", "Dyckia remotiflora"), # Bromeliaceae family 
  c("Tillandsia fasciculata", "Brocchinia micrantha") 
)

# # 3. Apply the function to each pair of taxa
all_summaries_nuclear <- do.call(rbind, lapply(taxa_pairs_nuclear, function(pair) {
  get_node_age_summary(pair[1], pair[2], beast_tree_bd)
}))
# 
# # 4. Print the results
print(all_summaries_nuclear)
# 
# # 5. Optionally, save the results to a file
write.csv(all_summaries_nuclear, "figures/node_age_summaries_nuclear.csv", row.names = FALSE)

#---------------------------------------# 
# end of the previous section 
#---------------------------------------#  

## Full plastome dating ages: 
plastome_beast_tree_bd_path <- "data/trees/plastome_beast_mcc_renamed.nexus"
pl_beast_tree_bd <- read.beast(plastome_beast_tree_bd_path)
pl_beast_tree_bd@phylo$tip.label <- gsub("_", " ", pl_beast_tree_bd@phylo$tip.label) 
# beast_tree_bd@phylo <- process_tree_tips_nuclear(beast_tree_bd@phylo, df_species)
# beast_tree_bd@phylo$tip.label <- gsub("'", "", beast_tree_bd@phylo$tip.label)


taxa_pairs_plastome <- list(
  c("Typha latifolia", "Typha domingensis"), # Typha group 
  c("Brocchinia micrantha (NC081906)", "Brocchinia paniculata (NC085608)"), # Brocchinoideae subfamily 
  c("Lindmania longipes", "Hechtia mooreana"), # Linmanioideae --> the node age is the crown age since there is only one taxon in the subfamily, so the stem node is the root of the tree
  c("Navia igneosicola (NC085611)", "Hechtia mooreana"), # Navioideae subfamily --> no crown age since there is only one taxon in the subfamily, so the stem node is the root of the tree (after trimming repeated species)
  c("Mesoamerantha malvernii", "Hechtia mooreana"), # Hechtioideae subfamily
  c("Catopsis nitida", "Glomeropitcairnia erectiflora"), # Tillandsioideae 
  c("Pitcairnia nuda", "Deuterocohnia abstrusa"), # Pitcairnioideae subfamily
  c("Puya clava-herculis", "Puya raimondii (NC062148)" ), # Puyoideae subfamily that is a monophyletic group in the plastome tree, so the node age is the crown age and the stem node is the root of the tree (after trimming repeated species 
  c("Puya alpestris", "Puya coerulea" ), # Puya group that is paraphyletic in Bromeloideae 
  c("Deinacanthon urbanianum", "Ananas comosus"), # Bromelioideae subfamily 
  c("Deinacanthon urbanianum", "Ochagavia carnea"), # Deinacanthon-Ochagavia clade , # Orthophytum through Siqueiranthus clade 
  c("Tillandsia extensa", "Tillandsia hubertiana"), # Tillandsia 1 
  c("Tillandsia australis", "Tillandsia cereicola"), # Tillandsia 2
  c("Guzmania cerrohoyaensis", "Guzmania nubigena"), # Guzmania 
  c("Vriesea minutiflora", "Vriesea drepanocarpa"), # # Vriesea is monophyeletic in the plastome tree 
  c( "Vriesea dubia", "Mezobromelia capituligera"), # Mezobromelia-Vriesea  group, small monophyletic Vriesea group that is sister to Mezobromelia in the plastome tree 
  c("Catopsis nitida", "Catopsis sessiliflora"), # Catopsis 
  c("Neoglaziovia burle-marxii", "Aechmea bracteata"), # core Bromelioideae + Cryptanthoid clade (Aechmea 1 through Chevaliera, incl. Ananas/Cryptanthus/Orthophytum)
  c("Neoglaziovia variegata", "Aechmea bracteata"), # core Bromelioideae sensu stricto: all Aechmea through Neoglaziovia variegata; sister to the Cryptanthoid clade 
  c("Puya alpestris", "Ananas comosus"), # Puya-Bromelioideae group that is paraphyletic in the plastome tree, so the node age is the crown age and the stem node is the root of the tree (after trimming repeated species)
  c("Tillandsia chaetophylla", "Brocchinia micrantha (NC081906)")
)

pl_beast_tree_bd@phylo$tip.label[grep("Tillandsia cere", pl_beast_tree_bd@phylo$tip.label)]
  

# # 3. Apply the function to each pair of taxa
all_summaries_plastome <- do.call(rbind, lapply(taxa_pairs_plastome, function(pair) {
  get_node_age_summary(pair[1], pair[2], pl_beast_tree_bd)
}))
# 
# # 4. Print the results
print(all_summaries_plastome)
# 
# # 5. Optionally, save the results to a file
write.csv(all_summaries_plastome, "figures/node_age_summaries_plastome.csv", row.names = FALSE)
