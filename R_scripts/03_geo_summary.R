# Step 3: Analyze geographic coverage and decide on area grouping
library(tidyverse)

# Reload cleaned data
brom_raw <- read_csv("/Users/bingli/Documents/Github/PlastomeGenomeAss/metadata/Brom_biogeo.csv",
                     skip = 2, col_names = FALSE, show_col_types = FALSE)

col_names <- c("idx", "accessionID", "species_name", "subfamily", "NA1", 
               "Guyana_S", "Brazilian_S", "Amazonia", "Andes", "Central_Am",
               "Caribbean", "N_South_Am", "North_Am", "Atacama", 
               "Coastal_Chile", "West_Afr", "Juan_Fernandez")

names(brom_raw) <- col_names[1:ncol(brom_raw)]

geo_cols <- c("Guyana_S", "Brazilian_S", "Amazonia", "Andes", "Central_Am",
              "Caribbean", "N_South_Am", "North_Am", "Atacama", 
              "Coastal_Chile", "West_Afr", "Juan_Fernandez")

brom_clean <- brom_raw %>%
  select(accessionID, species_name, subfamily, all_of(geo_cols)) %>%
  filter(accessionID != "missing data") %>%
  mutate(across(all_of(geo_cols), ~replace_na(as.numeric(.), 0)))

# Geographic coverage summary
cat("=== GEOGRAPHIC COVERAGE ===\n")
cat("Total species:", nrow(brom_clean), "\n\n")

coverage <- brom_clean %>%
  select(all_of(geo_cols)) %>%
  summarise(across(everything(), sum)) %>%
  pivot_longer(everything(), names_to = "Region", values_to = "Count") %>%
  arrange(desc(Count))

print(coverage)

cat("\n=== SPECIES PER SUBFAMILY ===\n")
print(table(brom_clean$subfamily))

cat("\n=== RECOMMENDATIONS ===\n")
cat("Total geographic columns: 12\n")
cat("BioGeoBears recommends: 4-6 areas for computational efficiency\n")
cat("Number of possible states with 6 areas:", 
    2^6 - 1, "(manageable)\n")
cat("Number of possible states with 12 areas:",
    2^12 - 1, "(too many - computational issues)\n")
