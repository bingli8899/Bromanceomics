# Stage 1 of the plastome biogeography input: one tip per identified species in the dated
# plastome tree (557 tips, including the two Typha outgroups) and the 11-area range matrix
# (Appendix 5 before the range review). Stage 2, build_revised_ranges.R, removes Typha and the
# misidentified Pitcairnia punicea, applies the range review and writes the 10-, 9- and 7-area
# files used in the analyses.
# Run from the repository root after scripts/09_figures/plot_plastome_chronogram.R, which writes
# data/trees/plastome_beast_mcc_renamed.nexus.
# Writes data/biogeography/all_plastid_genes_mcc_beast_rooted_uniqueTaxa.tre and
# data/biogeography/Brom_biogeobears.txt (557 tips, areas A-K).
library(tidyverse)
library(readr)
library(ape)
library(phytools)
library(treeio)
# Load raw data
biogeopath <- "data/biogeography"
brom_raw <- read_csv(file.path(biogeopath, "Brom_biogeo.csv"))

# Check structure
dim(brom_raw)
head(brom_raw)

print("Rows with 'missing data':")
missing_idx <- which(is.na(rowSums(brom_raw[,6:17])) | 
                       apply(brom_raw[,6:17], 1, function(x) any(x == "missing data", na.rm=TRUE)))
if(length(missing_idx) > 0) print(brom_raw[missing_idx, 1:4])

# Check empty rows
empty_idx <- which(apply(brom_raw[,6:17], 1, function(x) all(is.na(x))))
print(paste("Empty data rows:", length(empty_idx)))
brom_raw$species_name[empty_idx]
brom_raw_pruned <- brom_raw[!seq_len(nrow(brom_raw)) %in% empty_idx, ]

# Assign proper column names
col_names <- c("idx", "accessionID", "species_name", "subfamily", "NA1", 
               "Guyana_S", "Brazilian_S", "Amazonia", "Andes", "Central_Am",
               "Caribbean", "N_South_Am", "North_Am", "Atacama", 
               "Coastal_Chile", "West_Afr", "Juan_Fernandez")

names(brom_raw_pruned) <- col_names[seq_len(ncol(brom_raw_pruned))]
print(paste("Cleaned columns:", names(brom_raw_pruned)))

# Filter and clean
geo_cols <- c("Guyana_S", "Brazilian_S", "Amazonia", "Andes", "Central_Am",
              "Caribbean", "N_South_Am", "North_Am", "Atacama", 
              "Coastal_Chile", "Juan_Fernandez")
brom_clean <- brom_raw_pruned %>%
  select(accessionID, species_name, subfamily, all_of(geo_cols)) %>%
  # Remove rows with missing data
  filter(accessionID != "missing data") %>%
  # Replace NA with 0 in geographic columns
  mutate(across(all_of(geo_cols), ~replace_na(as.numeric(.), 0)))

cat("Rows of clean brom dataset:", nrow(brom_clean), "\n")
print(head(brom_clean[1:12], 5))

# among all geo_cols, check which col is composed of all missing values:
# Check how many rows have 1 in each geo_col
geo_ones_counts <- sapply(brom_clean[geo_cols], function(x) sum(x == 1, na.rm = TRUE))
print("Number of rows with 1 in each geographic column:")
print(geo_ones_counts)

# West Africa has no sampled species and is not used; the other eleven areas are kept.
# Ochagavia elegans is the only sampled species of the Juan Fernandez Islands.
selected_geo_cols <- geo_cols
brom_clean$Juan_Fernandez[brom_clean$species_name == "Ochagavia elegans"] <- 1 

#-------------------------# 
# Tree clean-up 
#-------------------------# 
## Now let's examine the phylogenetic tree to ensure species names are unique 
# Load phylogenetic tree
beast_tree <- read.beast("data/trees/plastome_beast_mcc_renamed.nexus")

# First, replace underscores with spaces (but keep suffix intact)
beast_tree@phylo$tip.label <- gsub("__(.*?)$", " (\\1)", beast_tree@phylo$tip.label)
beast_tree@phylo$tip.label <- gsub("_", " ", beast_tree@phylo$tip.label)
base_species_names <- sub(" \\(.*?\\)$", "", beast_tree@phylo$tip.label)

print(paste("Number of tree tips:", length(beast_tree@phylo$tip.label))) # 583 
# Remove unidentified species from tree# Remove species that are unidentified 
tip_species <- beast_tree@phylo$tip.label 
species_to_remove <- tip_species[grep(" sp\\.$| sp\\. ", tip_species)]
print(species_to_remove) # removed 9 species which are unidentified 
beast_tree@phylo <- drop.tip(beast_tree@phylo, species_to_remove)

# A few species to remove: 
hybird_sp <- "Tillandsia tricolor x Tillandsia fasciculata"
beast_tree@phylo <- drop.tip(beast_tree@phylo, hybird_sp)
print(paste("Number of tree tips after removal:", length(beast_tree@phylo$tip.label))) # 573 taxa remained (1 hybird and 9 unidentified species removed)

# remove species 
# Those species have the same sequence with the reference --> assembly issues 
species_to_remove2 <- c("Pitcairnia breedlovei (SRR31371543)", 
                        "Deuterocohnia brevifolia", 
                        "Pitcairnia lanuginosa")
beast_tree@phylo$tip.label[grep(beast_tree@phylo$tip.label, pattern = "Pitcairnia breedlovei")]
beast_tree@phylo <- drop.tip(beast_tree@phylo, species_to_remove2)
print(paste("Number of tree tips after removal:", length(beast_tree@phylo$tip.label))) # 573 taxa remained  --> The beast tree does not contain those species 
sapply(species_to_remove2, function(sp) {
  grep(sp, beast_tree@phylo$tip.label, value = TRUE)
}) 

beast_tree@phylo$tip.label <- gsub("Pitcairnia breedlovei \\(NC080307\\)", "Pitcairnia breedlovei", beast_tree@phylo$tip.label)
beast_tree@phylo$tip.label <- gsub("Aechmea nudicaulis \\(SRR13700328\\)", "Aechmea nudicaulis", beast_tree@phylo$tip.label) 

beast_tree@phylo$tip.label[ # just double check 
  grepl("NC080307|SRR13700328",
        beast_tree@phylo$tip.label)]

# Find tips with parenthetical suffixes (indicating duplicates from different accessions)
tips_with_suffix <- grep(" \\(.*?\\)$", beast_tree@phylo$tip.label, value = TRUE)

# Check monophyly of duplicate sets and collapse monophyletic ones
monophyletic_duplicates <- character(0)
paraphyletic_duplicates <- character(0)

if(length(tips_with_suffix) > 0) {
  base_names_with_suffix <- sub(" \\(.*?\\)$", "", tips_with_suffix)
  duplicate_base_species <- unique(base_names_with_suffix[duplicated(base_names_with_suffix)])
  
  cat("Number of species with multiple accessions:", length(duplicate_base_species), "\n")
  
  for(base_species in duplicate_base_species) {
    duplicate_tip_labels <- tips_with_suffix[base_names_with_suffix == base_species]
    cat("Processing:", base_species, "| Tips:", paste(duplicate_tip_labels, collapse = ", "), "\n")
    
    if(length(duplicate_tip_labels) > 1) {
      is_mono <- is.monophyletic(beast_tree@phylo, duplicate_tip_labels)
      
      if(is_mono) {
        cat(" -> Monophyletic: keeping one copy as '", base_species, "'\n", sep="")
        monophyletic_duplicates <- c(monophyletic_duplicates, base_species)
        
        # Drop all but the first tip, then rename the survivor
        tips_to_remove <- duplicate_tip_labels[-1]
        beast_tree@phylo <- drop.tip(beast_tree@phylo, tips_to_remove)
        idx <- which(beast_tree@phylo$tip.label == duplicate_tip_labels[1])
        beast_tree@phylo$tip.label[idx] <- base_species
      } else {
        cat(" -> NOT monophyletic: keeping all tips with original suffixes\n")
        paraphyletic_duplicates <- c(paraphyletic_duplicates, base_species)
      }
    }
  }
}

cat("\nMonophyletic duplicates (collapsed to one tip):\n")
print(monophyletic_duplicates)
cat("\nParaphyletic duplicates (retained with original suffixes):\n")
print(paraphyletic_duplicates)

# For species whose accessions are not monophyletic, keep only the better assembly 
beast_tree@phylo$tip.label[grepl(paste(paraphyletic_duplicates, collapse = "|"), beast_tree@phylo$tip.label)]
para_tips_to_remove <- c(
  "Brocchinia tatei (SRR31371550)", 
  "Puya laxa (SRR13700325)", 
  "Puya raimondii (SRR31371522)", 
  "Catopsis juncifolia (SRR15730940)" 
  ) # Those acc are chosen because their assembly quality is worse than the other one 
# remove those tips from the tree
beast_tree@phylo <- drop.tip(beast_tree@phylo, para_tips_to_remove) 
print(paste("Final number of tips in tree:", length(beast_tree@phylo$tip.label)))

# === Verification: check that monophyletic collapsing worked correctly ===
cat("\n--- Collapse verification ---\n")
# Check no base species name appears more than once in the tree 
#    (would indicate a failed collapse or unexpected duplicate)
all_base_names <- sub(" \\(.*?\\)$", "", beast_tree@phylo$tip.label)
remaining_dupes <- unique(all_base_names[duplicated(all_base_names)])
if(length(remaining_dupes) > 0) {
  cat("\nWARNING - these base names still appear more than once in tree:\n")
  for(sp in remaining_dupes) {
    matched_tips <- beast_tree@phylo$tip.label[all_base_names == sp]
    cat(" ", sp, "->", paste(matched_tips, collapse = ", "), "\n")
  }
} else {
  cat("No remaining duplicate base names in tree.\n")
}
cat("----------------------------\n")

beast_tree@phylo$tip.label <- gsub("  ", " ", beast_tree@phylo$tip.label)
print(paste("Final number of tips in tree:", length(beast_tree@phylo$tip.label)))

# 573 - 11 pairs + 1 of monophyletic species (12 species because one pair has three accessions) = 561 species in the beast tree
# remove four paraphyletic duplicates from the tree
# in total, there are 557 species left 

# change the brom_clean dataset:  
cat("\nChecking for species in brom_clean before renaming:\n")
cat("Aechmea nudicaulis matches:", sum(grepl("Aechmea nudicaulis", brom_clean$species_name)), "\n")
brom_clean$species_name[grep("Aechmea nudicaulis", brom_clean$species_name)]
cat("Pitcairnia breedlovei matches:", sum(grepl("Pitcairnia breedlovei", brom_clean$species_name)), "\n")
brom_clean$species_name[grep("Pitcairnia breedlovei", brom_clean$species_name)]

# Rename species - escape parentheses properly or use fixed=TRUE
brom_clean$species_name[grepl("Aechmea nudicaulis \\(SRR13700328\\)", brom_clean$species_name)] <- "Aechmea nudicaulis" 
brom_clean$species_name[grepl("Pitcairnia breedlovei \\(NC080307\\)", brom_clean$species_name)] <- "Pitcairnia breedlovei" 
cat("After renaming, Aechmea nudicaulis count:", sum(brom_clean$species_name == "Aechmea nudicaulis"), "\n")
cat("After renaming, Pitcairnia breedlovei count:", sum(brom_clean$species_name == "Pitcairnia breedlovei"), "\n") 

# Just ensure (double safty):
beast_tree@phylo$tip.label <- gsub("Aechmea nudicaulis \\(SRR13700328\\)", "Aechmea nudicaulis", beast_tree@phylo$tip.label) 
beast_tree@phylo$tip.label <- gsub("Pitcairnia breedlovei \\(NC080307\\)", "Pitcairnia breedlovei", beast_tree@phylo$tip.label)  

brom_clean_copy <- brom_clean
beast_tree_copy <- beast_tree 

brom_clean <- brom_clean_copy
beast_tree <- beast_tree_copy 

# check beast_tree@phylo$tip.label and brom_clean$species_name to see match 
# Extract tip labels and species names for comparison
tip_species <- beast_tree@phylo$tip.label
brom_species <- brom_clean$species_name
in_both <- intersect(tip_species, brom_species)
in_tree_only <- setdiff(tip_species, brom_species)
cat("Species in both tree and biogeography data:", length(in_both), "\n")
cat("Species only in tree (before name updates):", length(in_tree_only), "\n")
if(length(in_tree_only) > 0) {
  cat("These species are in tree but not in brom_clean:\n")
  print(in_tree_only)
}
#------- examined to this place 

# Now, change the species in the monophyletic list in brom_clean
# species in monophyletic list should be removed suffix in the tree: 
print(paste("Monophyletic species with suffixes removed:", monophyletic_duplicates))
repeated_list <- list()
for (sp in monophyletic_duplicates) {
  matches <- brom_clean$species_name[grepl(sp, brom_clean$species_name)]
  if (length(matches) > 0) {
    repeated_list[[sp]] <- matches
  }
  print(paste("brom_clean contains those tips for", sp, ":", 
              paste(matches, collapse = ", ")))
}
all_repeated_tips <- unique(unlist(repeated_list))
print(paste("Repeated list:", all_repeated_tips))

grep(all_repeated_tips[1], brom_clean$species_name)

for (tip in all_repeated_tips) {
  idx <- grep(tip, brom_clean$species_name, fixed = TRUE)
  cat("\nTip:", tip, "\n")
  cat("Indices:", paste(idx, collapse = ", "), "\n")
  cat("Matches:", paste(brom_clean$species_name[idx], collapse = ", "), "\n")
  brom_clean$species_name[idx] <- gsub(" \\(.*\\)", "", brom_clean$species_name[idx])
}

# Check for and remove duplicates in brom_clean
duplicate_species <- brom_clean$species_name[duplicated(brom_clean$species_name)]
if(length(duplicate_species) > 0) {
  cat("\nFound duplicated species in brom_clean:\n")
  print(unique(duplicate_species))
  cat("Keeping first occurrence of each duplicate, removing others\n")
  # Keep only first occurrence of each species
  brom_clean <- brom_clean %>%
    distinct(species_name, .keep_all = TRUE)
  cat("After deduplication, brom_clean has", nrow(brom_clean), "rows\n")
}

# Recalculate tip_species to reflect current tree state after all modifications
tip_species <- beast_tree@phylo$tip.label

brom_clean <- brom_clean %>%
  filter(species_name %in% tip_species)
in_brom_only <- setdiff(brom_clean$species_name, tip_species)
in_tree_only <- setdiff(tip_species, brom_clean$species_name) 
cat("\nSpecies only in tree after filtering brom_clean:", length(in_tree_only), "\n")
if(length(in_tree_only) > 0) {
  cat("Missing species:\n")
  print(in_tree_only)
}
cat("Species only in brom_clean only:", length(in_brom_only), "\n") 

# To make clean data, needs to add "_" to fill in the empty space in species name 
brom_clean <- brom_clean %>%
  mutate(species_name = gsub(" ", "_", species_name)) %>%
  # Replace parentheses with underscores for BioGeoBEARS compatibility
  mutate(species_name = gsub("\\(", "", species_name)) %>%
  mutate(species_name = gsub("\\)", "", species_name)) %>%
  # Replace periods with underscores for BioGeoBEARS compatibility
  mutate(species_name = gsub("\\.", "", species_name))

# Check repeated values in brom_clean
length(brom_clean$species_name)
length(unique(brom_clean$species_name))

# double check: 
duplicate_brom_species <- brom_clean$species_name[duplicated(brom_clean$species_name)]
cat("Number of duplicate species in brom_clean:", length(duplicate_brom_species), "\n")

# Phylip files cannot handle ( )
beast_tree_copy <- beast_tree
beast_tree_copy@phylo$tip.label <- gsub(" ", "_", beast_tree_copy@phylo$tip.label)
# Replace parentheses to match geography file format
beast_tree_copy@phylo$tip.label <- gsub("\\(", "", beast_tree_copy@phylo$tip.label)
beast_tree_copy@phylo$tip.label <- gsub("\\)", "", beast_tree_copy@phylo$tip.label)
beast_tree_copy@phylo$tip.label <- gsub("\\.", "", beast_tree_copy@phylo$tip.label)

# Check brom_clean matches tree tip labels
tree_species_clean <- beast_tree_copy@phylo$tip.label
tree_species_clean <- gsub(" ", "_", tree_species_clean) # just ensure 
data_species_clean <- brom_clean$species_name 
tip_species_clean <- gsub(" ", "_", tree_species_clean) # just ensure 
unique_in_tree <- setdiff(tree_species_clean, data_species_clean) 
unique_in_data <- setdiff(data_species_clean, tree_species_clean) 
cat("Species in tree but not in brom_clean:", length(unique_in_tree), "\n")
cat("Species in brom_clean but not in tree:", length(unique_in_data), "\n") 

cat("Final brom_clean rows:", nrow(brom_clean), "\n")
cat("Species in tree:", length(beast_tree@phylo$tip.label), "\n")
cat("Species overlap:", sum(brom_clean$species_name %in% tip_species_clean), "\n")

stopifnot(length(selected_geo_cols) == 11,
          setequal(beast_tree_copy@phylo$tip.label, brom_clean$species_name))

# Summary of geographic coverage by region
coverage <- brom_clean |>
    select(all_of(selected_geo_cols)) |>
    summarise(across(everything(), sum)) |>
    pivot_longer(everything(), names_to = "Region", values_to = "Count") |>
    arrange(desc(Count))
print(coverage)

# For each geographical region col, each row could have multiple occurrence
# Examine number of geographic regions per species
regions_per_species <- brom_clean |>
  mutate(n_regions = rowSums(select(brom_clean,
                                    all_of(selected_geo_cols)) == 1)) |>
  select(accessionID, species_name, n_regions)
cat("\nNumber of geographic regions per species:\n")
print(table(regions_per_species$n_regions))
cat("\nSpecies with most geographic regions:\n")
print(head(regions_per_species |> arrange(desc(n_regions)), 10))

# Create binary string for each species
brom_phylip <- brom_clean %>%
  mutate(binary = apply(select(., all_of(selected_geo_cols)), 1, 
                        function(x) paste(as.integer(x), collapse = ""))) %>%
  select(species_name, binary)

# Save this tree with underscores in tip labels to match geography file
write.tree(beast_tree_copy@phylo, file = file.path(biogeopath, "all_plastid_genes_mcc_beast_rooted_uniqueTaxa.tre"))
beast_tree_copy@phylo$tip.label[is.na(beast_tree_copy@phylo$tip.label)]

# Write PHYLIP format file
outfile <- file.path(biogeopath, "Brom_biogeobears.txt")

# Save in PHYLIP format for BioGeoBears
n_species <- nrow(brom_clean)
n_areas <- length(selected_geo_cols)
area_codes <- paste(LETTERS[1:n_areas], collapse = " ")
# Write header: number_of_species number_of_areas (area codes)
# Format must exactly match: "20\t4\t(A B C D)\n"
writeLines(paste0(n_species, "\t", n_areas, "\t(", area_codes, ")"), outfile)
write.table(brom_phylip, file = outfile, append = TRUE, 
            col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")

cat("\nFile saved to:", outfile, "\n")
cat("Format: species_name\tbinary_range\n")
cat("Header:", n_species, "\t", n_areas, "\t(", area_codes, ")\n", sep="")
print(head(brom_phylip, 5))

# clearly printing out what are the letters means in the brom_phylip dataset 
# correct mapping of letters to geographic regions 
for (i in seq_along(selected_geo_cols)) {
  cat(LETTERS[i], "=", selected_geo_cols[i], "\n")
}
