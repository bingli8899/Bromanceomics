library(ape) 
library(ggplot2)
library(ape) 
library(ggtree)
library(phytools)
library(treeio)
library(strap)
library(tidytree)
library(ggfun)
library(grid)
library(tidytree)
library(stringr)

source("scripts/09_figures/utilities.R")
visual_outdir <- "figures"
dir.create(visual_outdir, showWarnings = FALSE)

# Load dataset and tree: 
df <- read.csv("data/accessions/accession_to_species.tsv", sep = "\t")
subfamily_data <- read.csv("data/accessions/genus_to_subfamily.csv")
# We re-calibrate the tree with Givnish et al. 2014: 
beast_tree_bd <- treeio::read.beast("data/trees/plastome_beast_mcc.tre") 

#-----------------------------------------#  
# process birth death tree --> beast_tree_bd 
beast_tree_bd@phylo <- process_tree_tips(beast_tree_bd@phylo, df) 
beast_tree_bd@phylo$tip.label <- sub("__(.*)", " (\\1)", beast_tree_bd@phylo$tip.label)
beast_tree_bd@phylo$tip.label <- gsub("_", " ", beast_tree_bd@phylo$tip.label) 
beast_tree_bd@phylo$tip.label <- sub("^Puya$", "Puya sp.", beast_tree_bd@phylo$tip.label)  
beast_tree_bd@phylo$tip.label <- sub("Aechmea nudicaulis  \\(SRR13700328\\)", 
                              "Aechmea nudicaulis", beast_tree_bd@phylo$tip.label) 
beast_tree_bd@phylo$tip.label <- sub("^Aechmea$", "Aechmea sp.", beast_tree_bd@phylo$tip.label)
beast_tree_bd <- treeio::drop.tip(
  beast_tree_bd,
  c("Pitcairnia lanuginosa",
    "Deuterocohnia brevifolia",
    "Pitcairnia breedlovei (SRR31371543)"
  ))
# 583 is the correct number of taxa 
print(paste("Number of tips before dropping:", length(beast_tree_bd@phylo$tip.label)))
print(paste("first 5 of tree tips:", head(beast_tree_bd@phylo$tip.label)))
print(beast_tree_bd) # looks good 

# save this tree 
beast_tree_bd_copy <- beast_tree_bd 
beast_tree_bd_copy@phylo$tip.label <- gsub(" ", "_", beast_tree_bd_copy@phylo$tip.label)
write.beast(
  beast_tree_bd_copy,
  file = "data/trees/plastome_beast_mcc_renamed.nexus"
)

# Visualization section 

#-----------------------------------------# 
# 1. Visualization of beast birth death model 
beast_tree_bd@phylo$tip.label <- sub("Pitcairnia breedlovei \\(NC080307\\)", 
                                  "Pitcairnia breedlovei",
                                  beast_tree_bd@phylo$tip.label)
beast_tree_bd@phylo$tip.label <- sub("Aechmea nudicaulis (SRR13700328)",
                                  "Aechmea nudicaulis",
                                  beast_tree_bd@phylo$tip.label)

# Assign genus and subfamily: 
tip_metadata <- assign_genus_subfamily(
  tree = beast_tree_bd@phylo,
  genus_to_subfamily = subfamily_data)  

subfamily_colors <- c(
  Bromelioideae     = "#D55E00",  
  Tillandsioideae   = "#0072B2",  
  Pitcairnioideae   = "#009E73", 
  Puyoideae         = "#CC79A7", 
  Navioideae        =  "tomato",  
  Hechtioideae      = "yellowgreen",  
  Lindmanioideae    = "plum",  
  Brocchinioideae   = "#56B4E9", 
  Typhaceae         = "#000000"   
)
tip_color_vec <- subfamily_colors[tip_metadata$subfamily]
any(is.na(tip_color_vec))

beast_tree_bd_copy <- beast_tree_bd
node_to_rotate <- getMRCA(beast_tree_bd_copy@phylo,
                          c("Pitcairnia punicea", "Puya nitida"))
beast_tree_bd_copy@phylo <- ape::rotate(beast_tree_bd_copy@phylo, 
                                    node_to_rotate)

p <- plot_beast_node_ages(
  tree = beast_tree_bd_copy,
  tip_metadata = tip_metadata,
  subfamily_colors = subfamily_colors,
  output_file = file.path(visual_outdir, "fullplastome_beast_birth_death.pdf") 
)

#-----------------------------------------#  
# Build table for node ages 
#-----------------------------------------#   
# Build table for Birth Death model 
node_info <- beast_tree_bd@data 

# root 
root <- getMRCA(beast_tree_bd@phylo, c("Typha latifolia", "Dyckia sp."))
root_age <- node_info$height[node_info$node == root]; print(root_age)
hpd_root <- node_info$height_0.95_HPD[node_info$node == root][[1]]; print(hpd_root)

# Bromeliaceae 
node_bromeliaceae <- getMRCA(beast_tree_bd@phylo, 
                          c(beast_tree_bd@phylo$tip.label[grep("Brocchinia micrantha", beast_tree_bd@phylo$tip.label)[1]], 
                            "Catopsis morreniana")) 
node_age_Bromeliaceae <- node_info$height[node_info$node == node_bromeliaceae]; print(node_age_Bromeliaceae)
hpd_Bromeliaceae <- node_info$height_0.95_HPD[node_info$node == node_bromeliaceae][[1]]; print(hpd_Bromeliaceae)

# The node age for all monophyletic Pitcairnoideae group 
node_Pit <- getMRCA(beast_tree_bd@phylo, c("Pitcairnia rubiginosa", "Dyckia sp.")) 
node_age_Pit <- node_info$height[node_info$node == node_Pit]; print(node_age_Pit)
hpd_Pit <- node_info$height_0.95_HPD[node_info$node == node_Pit][[1]]; print(hpd_Pit)

# Puyoideae group 
node_Puya <- getMRCA(beast_tree_bd@phylo, c("Puya nitida", "Puya macropoda"))
node_age_Puya <- node_info$height[node_info$node == node_Puya]; print(node_age_Puya)
hpd_Puya <- node_info$height_0.95_HPD[node_info$node == node_Puya][[1]]; print(hpd_Puya)

# Bromelioideae 
node_Brome <- getMRCA(beast_tree_bd@phylo, c("Bromelia agavifolia", "Deinacanthon urbanianum"))
node_age_Brome <- node_info$height[node_info$node == node_Brome]; print(node_age_Brome)
hpd_Brome <- node_info$height_0.95_HPD[node_info$node == node_Brome][[1]]; print(hpd_Brome)

# Bromelioideae + Puyoideae
node_Brome_Puya <- getMRCA(beast_tree_bd@phylo, c("Bromelia agavifolia", "Puya nitida"))
node_age_Brome_Puya <- node_info$height[node_info$node == node_Brome_Puya]; print(node_age_Brome_Puya)
hpd_Brome_Puya <- node_info$height_0.95_HPD[node_info$node == node_Brome_Puya][[1]]; print(hpd_Brome_Puya)

# Hechtioideae 
node_Hect <- getMRCA(beast_tree_bd@phylo, c("Hechtia glomerata", "Bakerantha purpusii"))
node_age_Hect <- node_info$height[node_info$node == node_Hect]; print(node_age_Hect)
hpd_Hect <- node_info$height_0.95_HPD[node_info$node == node_Hect][[1]]; print(hpd_Hect)

# Brocchinioideae
node_Broc <- getMRCA(beast_tree_bd@phylo, 
                     c("Brocchinia micrantha (NC081906)", "Brocchinia paniculata (NC085608)"))
node_age_Broc <- node_info$height[node_info$node == node_Broc]; print(node_age_Broc)
hpd_Broc <- node_info$height_0.95_HPD[node_info$node == node_Broc][[1]]; print(hpd_Broc)

# Tillandsioideae 
node_Till <- getMRCA(beast_tree_bd@phylo, 
                     c("Catopsis morreniana", "Mezobromelia capituligera")) 
node_age_Till <- node_info$height[node_info$node == node_Till]; print(node_age_Till)
hpd_Till <- node_info$height_0.95_HPD[node_info$node == node_Till][[1]]; print(hpd_Till)

# Lindmanioideae 
node_Lim <- getMRCA(beast_tree_bd@phylo, 
                    c("Connellia sp. GY-2021", "Lindmania longipes")) 
node_age_Lim <- node_info$height[node_info$node == node_Lim]; print(node_age_Lim)
hpd_Lim <- node_info$height_0.95_HPD[node_info$node == node_Lim][[1]]; print(hpd_Lim)

# Navioideae 
node_Navia <- getMRCA(beast_tree_bd@phylo, 
                      c("Navia igneosicola (NC085611)", "Navia igneosicola (SRR31371521)"))
node_age_Navia <- node_info$height[node_info$node == node_Navia]; print(node_age_Navia)
hpd_Navia <- node_info$height_0.95_HPD[node_info$node == node_Navia][[1]]; print(hpd_Navia)

# Create summary table
beast_fullplastome_birth_death_aging_table <- data.frame(
  Clade = c("Root", "Bromeliaceae", "Pitcairnoideae", "Puyoideae", "Bromelioideae",
            "Bromelioideae + Puyoideae", "Hechtioideae", "Brocchinioideae",
            "Tillandsioideae", "Lindmanioideae", "Navioideae"),
  Node_Age = c(round(root_age, 2), round(node_age_Bromeliaceae, 2), round(node_age_Pit, 2), round(node_age_Puya, 2), round(node_age_Brome, 2),
               round(node_age_Brome_Puya, 2), round(node_age_Hect, 2), round(node_age_Broc, 2), round(node_age_Till, 2),
               round(node_age_Lim, 2), round(node_age_Navia, 2)),
  HPD_95_Range = c(
    paste(round(hpd_root[1], 2), "-", round(hpd_root[2], 2)),
    paste(round(hpd_Bromeliaceae[1], 2), "-", round(hpd_Bromeliaceae[2], 2)),
    paste(round(hpd_Pit[1], 2), "-", round(hpd_Pit[2], 2)),
    paste(round(hpd_Puya[1], 2), "-", round(hpd_Puya[2], 2)),
    paste(round(hpd_Brome[1], 2), "-", round(hpd_Brome[2], 2)),
    paste(round(hpd_Brome_Puya[1], 2), "-", round(hpd_Brome_Puya[2], 2)),
    paste(round(hpd_Hect[1], 2), "-", round(hpd_Hect[2], 2)),
    paste(round(hpd_Broc[1], 2), "-", round(hpd_Broc[2], 2)),
    paste(round(hpd_Till[1], 2), "-", round(hpd_Till[2], 2)),
    paste(round(hpd_Lim[1], 2), "-", round(hpd_Lim[2], 2)),
    paste(round(hpd_Navia[1], 2), "-", round(hpd_Navia[2], 2))
  )
)

# Save to file
write.table(beast_fullplastome_birth_death_aging_table, 
            file = "figures/node_ages_plastome.txt",
            sep = "\t", 
            row.names = FALSE, 
            quote = FALSE)
