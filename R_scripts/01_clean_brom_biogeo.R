library(tidyverse)
library(readr)

# Load raw data
brom_raw <- read_csv("metadata/Brom_biogeo.csv")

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

# Assign proper column names
col_names <- c("idx", "accessionID", "species_name", "subfamily", "NA1", 
               "Guyana_S", "Brazilian_S", "Amazonia", "Andes", "Central_Am",
               "Caribbean", "N_South_Am", "North_Am", "Atacama", 
               "Coastal_Chile", "West_Afr", "Juan_Fernandez")

names(brom_raw) <- col_names[seq_len(ncol(brom_raw))]
print(paste("Cleaned columns:", names(brom_raw)))
# Check if anything in NA1:
if ("NA1" %in% names(brom_raw)) {
    print(unique(brom_raw$NA1))
    print(paste("Non-NA values in NA1:", sum(!is.na(brom_raw$NA1))))
    print(brom_raw$NA1[!is.na(brom_raw$NA1)])
} # NA1 records potential missing data 
# For example, if a species only has species name, then it is a missing data 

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

cat("Rows of clean brom dataset:", nrow(brom_clean), "\n")
print(head(brom_clean[1:7], 7))

# among all geo_cols, check which col is composed of all missing values:
# Check how many rows have 1 in each geo_col
geo_ones_counts <- sapply(brom_clean[geo_cols], function(x) sum(x == 1, na.rm = TRUE))
print("Number of rows with 1 in each geographic column:")
print(geo_ones_counts)

# We don't have the west Africa Pitcairnia species 
# so that West_Afr column should be deleted 
# Juan_Fernandez only has one species, so remove this column and leave the species there as uncoded  
selected_geo_cols <- c("Guyana_S", "Brazilian_S", 
                "Amazonia", "Andes", "Central_Am",
              "Caribbean", "N_South_Am", "North_Am", 
              "Atacama", 
              "Coastal_Chile")
# Let's try those ten regions first 
brom_clean <- brom_clean %>%
  select(accessionID, species_name, subfamily, all_of(selected_geo_cols)) 

# Geographic coverage summary
# === Summary === 
cat("Total species:", nrow(brom_clean), "\n\n")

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
    mutate(n_regions = rowSums(select(brom_clean, all_of(selected_geo_cols)) == 1)) |>
    select(accessionID, species_name, n_regions)

cat("\nNumber of geographic regions per species:\n")
print(table(regions_per_species$n_regions))
cat("\nSpecies with most geographic regions:\n")
print(head(regions_per_species |> arrange(desc(n_regions)), 10))

cat(paste("Total geographic columns: \n", length(selected_geo_cols))) 
cat("Number of possible states with 6 areas:", 
    2^6 - 1, "(manageable)\n")
cat("Number of possible states with 12 areas:",
    2^7 - 1, "(too many - computational issues)\n")



