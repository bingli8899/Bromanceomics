library(ape)
library(treeio)
library(ggtree)
library(ggplot2)
library(dplyr)
library(tidyr)

source("scripts/09_figures/utilities.R")
dir.create("figures", showWarnings = FALSE)

genus_to_subfamily_df_path <- "data/accessions/genus_to_subfamily.csv"
nuclear_ml_tree_path <- "data/trees/nuclear_ml_gcf_scf.tree"
nuclear_astral_tree_path <- "data/trees/nuclear_wastral.tre"
nuclear_beast_tree_bd <- "data/trees/nuclear_beast_mcc.tree" 

df <- read.csv("data/accessions/nuclear_samples.csv", sep = ",")

# Define subfamily colors (adjust as needed)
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

# Read data
genus_to_subfamily <- read.csv(genus_to_subfamily_df_path)
beast_tree_bd <- read.beast(nuclear_beast_tree_bd)
ml_tree <- read.tree(nuclear_ml_tree_path)
astral_tree <- read.tree(nuclear_astral_tree_path)

# Now change the tree tips for beast tree phylo object 
beast_tree_bd@phylo <- process_tree_tips_nuclear(beast_tree_bd@phylo, df)  
beast_tree_bd@phylo$tip.label <- gsub("'", "", beast_tree_bd@phylo$tip.label)

tip_metadata <- assign_genus_subfamily(
  tree = beast_tree_bd@phylo,
  genus_to_subfamily = genus_to_subfamily)
tip_metadata$tip[which(is.na(tip_metadata$subfamily))]
tip_color_vec <- subfamily_colors[tip_metadata$subfamily]
any(is.na(tip_color_vec)) 

# Debug: Check what node labels exist
cat("Node labels in ASTRAL tree:\n")
print(astral_tree$node.label)
cat("\nNumber of nodes:", astral_tree$Nnode, "\n")

# Fix zero-length branches in ASTRAL tree
astral_tree$edge.length <- ifelse(astral_tree$edge.length == 0.0, 0.5, astral_tree$edge.length)

astral_tree$tip.label <- gsub("'", "", astral_tree$tip.label)
astral_tree$tip.label <- gsub("_", " ", astral_tree$tip.label)
astral_tree$tip.label <- gsub("Pitcarnia", "Pitcairnia", astral_tree$tip.label)

# Assign subfamily metadata
astral_metadata <- assign_genus_subfamily(astral_tree, genus_to_subfamily)

# Rename 'tip' to 'label' for ggtree compatibility
names(astral_metadata)[names(astral_metadata) == "tip"] <- "label"

# For BEAST tree, extract the phylo object first
beast_phylo <- as.phylo(beast_tree_bd)
beast_phylo$tip.label <- gsub("'", "", beast_phylo$tip.label)
beast_metadata <- assign_genus_subfamily(beast_phylo, genus_to_subfamily)
names(beast_metadata)[names(beast_metadata) == "tip"] <- "label"

node_to_show = getMRCA(astral_tree, c("Aechmea fasciata", "Acanthostachys pitcairnioides"))
#---------------------------------------------------# 
# Plot ASTRAL tree with PP support values (simplified)
#---------------------------------------------------# 
plot_astral_tree_with_pp <- function(tree, tip_metadata, subfamily_colors,
                                     node_to_highlight = NULL,
                                     node_label = NULL,
                                     output_file = "nuclear_ASTRAL_tree.pdf",
                                     width = 6, height = 6) {
  # Create base tree plot with tip labels colored by subfamily
  p <- ggtree(tree) %<+% tip_metadata + 
    geom_tiplab(aes(color = subfamily), size = 3, align = FALSE) +
    scale_color_manual(values = subfamily_colors, na.value = "grey50")
  
  # Highlight specific node in orange if provided
  if (!is.null(node_to_highlight)) {
    tree_data <- p$data
    node_data <- tree_data %>% filter(node == node_to_highlight)
    
    if (nrow(node_data) > 0) {
      # Add orange point for the specific node
      p <- p + geom_point(data = node_data,
                         aes(x = x, y = y),
                         size = 4, color = "orange", inherit.aes = FALSE)
      
      # Add label if provided
      if (!is.null(node_label)) {
        p <- p + geom_text(data = node_data,
                           aes(x = x, y = y, label = node_label),
                           size = 3, hjust = 1.2, vjust = -0.3,
                           color = "black", fontface = "bold", inherit.aes = FALSE)
      }
    }
  }
  
  # Final theme adjustments
  p <- p + theme_tree2() +
    theme(legend.position = "right",
          legend.title = element_text(size = 10),
          legend.text = element_text(size = 9)) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.3)))
  
  # Save to PDF
  pdf(output_file, width = width, height = height)
  print(p)
  dev.off()
  
  return(p)
}

#---------------------------------------------------# 
# Generate plots
#---------------------------------------------------# 

# Plot 1: ASTRAL tree with PP
p_astral <- plot_astral_tree_with_pp(
  astral_tree,
  astral_metadata,
  subfamily_colors,
  node_to_highlight = node_to_show,
  node_label = "0.81",
  output_file = "figures/nuclear_ASTRAL_tree.pdf"
)
 

# Plot 2: BEAST time-calibrated tree (without HPD intervals)
p_beast_bd <- plot_beast_node_ages(
  beast_tree_bd,
  beast_metadata,
  subfamily_colors,
  output_file = "figures/nuclear_BEAST_time_tree.pdf",
  plot_width = 6, plot_height = 6
)

# Display trees in RStudio for quick viewing
print(p_astral)
print(p_beast_bd)

#---------------------------------------------------#
# Extract and summarize node ages from BEAST tree (Birth-Death model) 
#---------------------------------------------------# 

### Check node ages 
node_info <- beast_tree_bd@data

# root 
root <- getMRCA(beast_tree_bd@phylo, c("Typha latifolia", "Deuterocohnia chrysantha"))
root_age <- node_info$height[node_info$node == root]; print(root_age)
hpd_root <- node_info$height_0.95_HPD[node_info$node == root][[1]]; print(hpd_root)

# Bromeliaceae 
node_bromeliaceae <- getMRCA(beast_tree_bd@phylo, 
                          c(beast_tree_bd@phylo$tip.label[grep("Brocchinia micrantha", beast_tree_bd@phylo$tip.label)[1]], 
                            "Deuterocohnia chrysantha")) 
node_age_Bromeliaceae <- node_info$height[node_info$node == node_bromeliaceae]; print(node_age_Bromeliaceae)
hpd_Bromeliaceae <- node_info$height_0.95_HPD[node_info$node == node_bromeliaceae][[1]]; print(hpd_Bromeliaceae)

# The node age for all monophyletic Pitcairnoideae group 
node_Pit <- getMRCA(beast_tree_bd@phylo, c("Fosterella spectabilis", "Deuterocohnia chrysantha")) 
node_age_Pit <- node_info$height[node_info$node == node_Pit]; print(node_age_Pit)
hpd_Pit <- node_info$height_0.95_HPD[node_info$node == node_Pit][[1]]; print(hpd_Pit)

# Puyoideae group 
node_Puya <- getMRCA(beast_tree_bd@phylo, c("Puya ramondii", "Puya macropoda"))
node_age_Puya <- node_info$height[node_info$node == node_Puya]; print(node_age_Puya)
hpd_Puya <- node_info$height_0.95_HPD[node_info$node == node_Puya][[1]]; print(hpd_Puya)

# Bromelioideae 
node_Brome <- getMRCA(beast_tree_bd@phylo, c("Ananas comosus var. bracteatus", "Acanthostachys pitcairnioides"))
node_age_Brome <- node_info$height[node_info$node == node_Brome]; print(node_age_Brome)
hpd_Brome <- node_info$height_0.95_HPD[node_info$node == node_Brome][[1]]; print(hpd_Brome)

# Bromelioideae + Puyoideae
node_Brome_Puya <- getMRCA(beast_tree_bd@phylo, c("Aechmea fasciata", "Puya macropoda"))
node_age_Brome_Puya <- node_info$height[node_info$node == node_Brome_Puya]; print(node_age_Brome_Puya)
hpd_Brome_Puya <- node_info$height_0.95_HPD[node_info$node == node_Brome_Puya][[1]]; print(hpd_Brome_Puya)

# Hechtioideae 
node_Hect <- getMRCA(beast_tree_bd@phylo, c("Hechtia lundelliorum", "Hechtia carlsoniae"))
node_age_Hect <- node_info$height[node_info$node == node_Hect]; print(node_age_Hect)
hpd_Hect <- node_info$height_0.95_HPD[node_info$node == node_Hect][[1]]; print(hpd_Hect)

# Brocchinioideae
node_Broc <- getMRCA(beast_tree_bd@phylo, 
                     c("Brocchinia micrantha", "Brocchinia paniculata"))
node_age_Broc <- node_info$height[node_info$node == node_Broc]; print(node_age_Broc)
hpd_Broc <- node_info$height_0.95_HPD[node_info$node == node_Broc][[1]]; print(hpd_Broc)

# Tillandsioideae 
node_Till <- getMRCA(beast_tree_bd@phylo, 
                     c("Catopsis floribunda", "Tillandsia fasciculata")) 
node_age_Till <- node_info$height[node_info$node == node_Till]; print(node_age_Till)
hpd_Till <- node_info$height_0.95_HPD[node_info$node == node_Till][[1]]; print(hpd_Till)

# Lindmanioideae (only one species so when it branched off)
node_Lim <- getMRCA(beast_tree_bd@phylo, 
                    c("Hechtia lundelliorum", "Lindmania longipes")) 
node_age_Lim <- node_info$height[node_info$node == node_Lim]; print(node_age_Lim)
hpd_Lim <- node_info$height_0.95_HPD[node_info$node == node_Lim][[1]]; print(hpd_Lim)

# Navioideae 
node_Navia <- getMRCA(beast_tree_bd@phylo, 
                      c("Navia splendens", "Navia saxicola"))
node_age_Navia <- node_info$height[node_info$node == node_Navia]; print(node_age_Navia)
hpd_Navia <- node_info$height_0.95_HPD[node_info$node == node_Navia][[1]]; print(hpd_Navia)

# Create summary table
beast_aging_table_birthdeath <- data.frame(
  Clade = c("Root", "Bromeliaceae", "Pitcairnoideae", "Puyoideae", "Bromelioideae",
            "Bromelioideae + Puyoideae", "Hechtioideae", "Brocchinioideae",
            "Tillandsioideae", "Lindmanioideae", "Navioideae"),
  Node_Age = c(round(root_age, 2), round(node_age_Bromeliaceae, 2), 
                round(node_age_Pit, 2), round(node_age_Puya, 2), 
                    round(node_age_Brome, 2),
               round(node_age_Brome_Puya, 2), round(node_age_Hect, 2), 
               round(node_age_Broc, 2), round(node_age_Till, 2),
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

# # Save to file
write.table(beast_aging_table_birthdeath, 
            file = "figures/node_ages_nuclear.txt",
            sep = "\t",
            row.names = FALSE,
            quote = FALSE)

#---------------------------------------------------#
# Integrate plastome and nuclear dating results 
#---------------------------------------------------# 

# Integrate two txt files: 
plastome_dating_file = "figures/node_ages_plastome.txt"
nuclear_dating_file = "figures/node_ages_nuclear.txt" 

plastome_dating <- read.table(plastome_dating_file, sep = "\t", header = TRUE)
nuclear_dating <- read.table(nuclear_dating_file, sep = "\t", header = TRUE) 

plastome_dating
nuclear_dating

# integrate two datasets together 
integrated_dating <- merge(plastome_dating, nuclear_dating, by = "Clade", suffixes = c("_plastome", "_nuclear"))
write.csv(integrated_dating, "figures/node_ages_plastome_nuclear.txt", row.names = FALSE, quote = FALSE)
