# Step 2: Clean Brom biogeography data
library(tidyverse)

# Read without header, then assign proper names
brom_raw <- read_csv("/Users/bingli/Documents/Github/PlastomeGenomeAss/metadata/Brom_biogeo.csv",
                     skip = 2, col_names = FALSE, show_col_types = FALSE)

# Assign proper column names
col_names <- c("idx", "accessionID", "species_name", "subfamily", "NA1", 
               "Guyana_S", "Brazilian_S", "Amazonia", "Andes", "Central_Am",
               "Caribbean", "N_South_Am", "North_Am", "Atacama", 
               "Coastal_Chile", "West_Afr", "Juan_Fernandez")

names(brom_raw) <- col_names[1:ncol(brom_raw)]

# Inspect
cat("Cleaned columns:\n")
print(names(brom_raw))

# Filter and clean
geo_cols <- c("Guyana_S", "Brazilian_S", "Amazonia", "Andes", "Central_Am",
              "Caribbean", "N_South_Am", "North_Am", "Atacama", 
              "Coastal_Chile", "West_Afr", "Juan_Fernandez")

brom_clean <- brom_raw %>%
  select(accessionID, species_name, subfamily, all_of(geo_cols)) %>%
  # Remove rows with missing data
  filter(accessionID != "missing data") %>%
  # Replace NA with 0 in geographic columns
  mutate(across(all_of(geo_cols), ~replace_na(as.numeric(.), 0)))

cat("\nCleaned data:\n")
cat("Rows:", nrow(brom_clean), "\n")
print(head(brom_clean[1:7], 5))
