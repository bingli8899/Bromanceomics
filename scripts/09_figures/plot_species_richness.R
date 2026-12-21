library(CoordinateCleaner)
library(ggplot2)
library(rgbif)
library(tidyverse)
library(dplyr)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(scales)
library(smoothr) 
library(ape)
library(ggtree)
library(treeio)
library(phytools)
library(mapdata)
library(viridis)
library(gridExtra)
library(data.table)

# Read the downloaded GBIF data
brom_gbif <- read.csv("data/gbif/0036222-260226173443078.csv", sep = "\t", header = TRUE, stringsAsFactors = FALSE)
names(brom_gbif)
head(brom_gbif)
# Clean the data
brom_gbif_clean <- brom_gbif %>%
  select(species, decimallatitude, decimallongitude) %>%
  drop_na(decimallatitude, decimallongitude, species)

# Define the geographic extent for the plot
lon_min <- -120
lon_max <- -34
lat_min <- -56
lat_max <- 40

# Create a bounding box and a spatial grid
bbox <- st_bbox(c(xmin = lon_min, xmax = lon_max, ymin = lat_min, ymax = lat_max), crs = st_crs(4326))
grid_sf <- st_make_grid(bbox, cellsize = 1, square = TRUE) %>%
  st_sf() %>%
  st_set_crs(4326)

# Get world map data
world_land <- ne_countries(scale = "medium", returnclass = "sf")

# Convert the GBIF data to a spatial object
brom_gbif_sf <- st_as_sf(brom_gbif_clean, coords = c("decimallongitude", "decimallatitude"), crs = 4326)

# Remove points that are in the ocean
brom_gbif_land <- st_join(brom_gbif_sf, world_land, join = st_intersects)
brom_gbif_on_land <- brom_gbif_land %>%
  filter(!is.na(iso_a2))

# Calculate species richness per grid cell
counts <- st_join(grid_sf, brom_gbif_on_land, join = st_intersects) %>%
  group_by(geometry) %>%
  summarise(species_richness = n_distinct(species, na.rm = TRUE), .groups = 'drop')

# Set up colors and breaks for the plot legend
max_richness <- max(counts$species_richness, na.rm = TRUE)
colors <- c("white", "lightblue", "#009E73", "#FFFF00", "orange", "red", "purple")
# Dynamic breaks based on richness range
breaks <- round(seq(0, max_richness, length.out = length(colors)))

# Generate the species richness plot
richness_plot <- ggplot() +
  geom_sf(data = counts, aes(fill = species_richness), color = NA) +
  geom_sf(data = world_land, fill = NA, color = "black", size = 0.2) +
  scale_fill_gradientn(
    colors = colors,
    breaks = breaks,
    na.value = "white",
    limits = c(0, max_richness)
  ) +
  coord_sf(xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max), expand = FALSE) +
  theme_minimal(base_size = 14) +
  labs(fill = "Species Richness",
       x = "Longitude", 
       y = "Latitude") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 8)
  ) +
  borders("world", colour = "black", size = 0.5)

# Save the plot to a PDF file
dir.create("figures", showWarnings = FALSE)
pdf(file="figures/bromeliaceae_richness_continuous.pdf", height=10, width=8)
print(richness_plot)
dev.off()

# Same map with richness classes
# Define breaks and labels for the richness categories
breaks <- c(-1, 0, 10, 25, 50, 75, 100, 150, 200, Inf)
labels <- c("0", "1-10", "11-25", "26-50", "51-75", "76-100", "101-150", "151-200", ">200")
colors <- c("white", "lightblue", "#90EE90", "#008000", "yellow", "orange", "red", "purple", "darkred")

# Create a new column with the richness categories
counts$richness_cat <- cut(counts$species_richness, breaks = breaks, labels = labels)

# Set up breaks for plotting later
x_breaks <- seq(lon_min, lon_max, by = 10)
y_breaks <- seq(lat_min, lat_max, by = 10) 

# Create the ggplot object
richness_cat_plot <- ggplot() +
  geom_sf(data = counts, aes(fill = richness_cat), color = NA) +
  geom_sf(data = world_land, fill = NA, color = "black", size = 0.2) +
  scale_fill_manual(
    values = colors,
    name = "Species Richness",
    labels = labels
  ) +
  coord_sf(xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max), expand = FALSE) +
  theme_minimal(base_size = 14) +
  labs(fill = "Local species richness",
       x = "Longitude", 
       y = "Latitude") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1), # x-axis text
    axis.text.y = element_text(angle = 45, hjust = 1),  # y-axis text
    legend.key = element_rect(colour = "black")
  ) +
  borders("world", colour = "black", size = 0.5) +
  geom_hline(yintercept = y_breaks, color = "grey", linetype = "dotted", linewidth = 0.5) +
  geom_vline(xintercept = x_breaks, color = "grey", linetype = "dotted", linewidth = 0.5)

pdf(file="figures/bromeliaceae_richness_categorical.pdf", height=8, width=8)
print(richness_cat_plot)
dev.off()
