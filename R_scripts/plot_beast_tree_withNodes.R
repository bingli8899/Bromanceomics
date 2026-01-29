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

setwd(getwd())
source("R_scripts/utilities.R")

# Load dataset and tree: 
df <- read.csv("accessionID_to_species_name_mapping.txt", sep = "\t")
subfamily_data <- read.csv("genus_to_subfamily.csv")
beast_tree <- treeio::read.beast("all_plastid_genes.mcc.tre") 
beast_tree@phylo <- process_tree_tips(beast_tree@phylo, df) 
beast_tree@phylo$tip.label <- sub("^Puya$", "Puya sp.", beast_tree@phylo$tip.label)  
beast_tree@phylo$tip.label <- sub("Aechmea nudicaulis  \\(SRR13700328\\)", 
                              "Aechmea nudicaulis", beast_tree@phylo$tip.label) 
beast_tree@phylo$tip.label <- sub("^Aechmea$", "Aechmea sp.", beast_tree@phylo$tip.label)

# Assign genus and subfamily: 
tip_metadata <- assign_genus_subfamily(
  tree = beast_tree@phylo,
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

age_nodes <- plot_beast_node_ages(
  tree = beast_tree,
  tip_metadata = tip_metadata,
  subfamily_colors = subfamily_colors,
  output_file = "fullplastome_beast.pdf"
)

# Check the age of certain nodes: 
# The node age for all monophyletic Pitcairnoideae group 
node_Pit <- getMRCA(beast_tree@phylo, c("Pitcairnia rubiginosa", "Dyckia sp.")) 
find_node_age_and_range(node_ages, node_Pit)

node_Puya_Pit <- getMRCA(beast_tree@phylo, c("Puya nitida", "Pitcairnia punicea"))
find_node_age_and_range(node_ages, node_Puya_Pit)

node_Brome <- getMRCA(beast_tree@phylo, c("Bromelia agavifolia", "Deinacanthon urbanianum"))
find_node_age_and_range(node_ages, node_Brome) 

node_Brome_Puya <- getMRCA(beast_tree@phylo, c("Bromelia agavifolia", "Puya coerulea"))
find_node_age_and_range(node_ages, node_Brome_Puya) 

node_Hect <- getMRCA(beast_tree@phylo, c("Hechtia glomerata", "Bakerantha purpusii"))
find_node_age_and_range(node_ages, node_Hect) 

node_Broc <- getMRCA(beast_tree@phylo, 
                     c("Brocchinia micrantha (NC081906)", "Brocchinia paniculata (NC085608)"))
find_node_age_and_range(node_ages, node_Broc)  

node_Till <- getMRCA(beast_tree@phylo, 
                     c("Catopsis morreniana", "Mezobromelia capituligera")) 
find_node_age_and_range(node_ages, node_Till) 

node_Lim <- getMRCA(beast_tree@phylo, 
                    c("Connellia sp. GY-2021", "Lindmania longipes")) 
find_node_age_and_range(node_ages, node_Lim) 

node_Navia <- getMRCA(beast_tree@phylo, 
                      c("Navia igneosicola (NC085611)", "Navia igneosicola (SRR31371521)"))
find_node_age_and_range(node_ages, node_Navia) 

node_Puya <- getMRCA(beast_tree@phylo, 
                     c("Puya coerulea", "Puya alpestris"))
find_node_age_and_range(node_ages, node_Puya) 

node_Puya_brom <- getMRCA(beast_tree@phylo, 
                     c("Puya coerulea", "Bromelia agavifolia"))
find_node_age_and_range(node_ages, node_Puya_brom) 

node_Typha <- getMRCA(beast_tree@phylo, 
                      c("Typha latifolia", "Typha domingensis"))
find_node_age_and_range(node_ages, node_Typha) 

node_bromeliaceae <- getMRCA(beast_tree@phylo, 
                          c(beast_tree@phylo$tip.label[grep("Brocchinia micrantha", beast_tree@phylo$tip.label)[1]], 
                            "Catopsis morreniana")) 
find_node_age_and_range(node_ages, node_bromeliaceae) 


beast_tree@phylo$tip.label[227]
