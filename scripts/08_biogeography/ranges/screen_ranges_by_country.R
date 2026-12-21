# Screen the coded plastome ranges (Brom_biogeo_557sp.csv) against GBIF occurrence records.
# Run from the repository root:  Rscript scripts/08_biogeography/ranges/screen_ranges_by_country.R
#
# Two independent ways of placing each record in a broad block:
#   (1) COUNTRY method: point-in-polygon against Natural Earth 1:50m country polygons (primary)
#   (2) BOX method: latitude/longitude rules only (cross-check)
# Blocks:  H = USA | E = Mexico + Central America | F = Caribbean islands | FG = Trinidad & Tobago
#          CL = Chile | B = E Brazil, Paraguay, Uruguay, Argentina east of 58W | NW = rest of South America
# A species is flagged when
#   UNCODED: a block that is not coded holds >= 25% of its records and >= 5 records
#   EMPTY:   a coded block holds no records, for species with >= 20 records
# Fractions are of all retained records, including the few that cannot be assigned a country.
# Species with 3-7 records are screened too and marked sparse; species with 2 or fewer are not screened.
# Flags are leads to check by hand, not corrections.
#
# Known limits of the GBIF download (filter.json): Belize and El Salvador were not requested;
# only records identified to species rank are included (no subspecies/variety-rank records).

suppressMessages({library(sf)})
sf_use_s2(FALSE)
bgb  <- "data/biogeography"
# records after the institution-proximity filter, written by scripts/08_biogeography/ranges/screen_ranges_against_area_map.py (run that first)
gbif <- read.delim("data/gbif/gbif_records_used_after_institution_filter.tsv", stringsAsFactors = FALSE)
names(gbif) <- c("genus", "species", "lat", "lon")
n_raw <- nrow(gbif)
gbif <- gbif[is.finite(gbif$lat) & is.finite(gbif$lon) &
             gbif$lon > -125 & gbif$lon < -30 & gbif$lat > -56 & gbif$lat < 50, ]   # conterminous Americas only
cat("GBIF records:", n_raw, "| kept (Americas, valid coordinates):", nrow(gbif), "\n")

# ---------------- (1) country method ----------------
world <- rnaturalearth::ne_countries(scale = 50, returnclass = "sf")[, "admin"]
world <- st_make_valid(world)
u   <- unique(gbif[, c("lat", "lon")])
pts <- st_as_sf(u, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
hit <- suppressMessages(st_join(pts, world, join = st_intersects, left = TRUE))
hit <- hit[!duplicated(hit[, c("lat", "lon"), drop = TRUE]), ]
miss <- is.na(hit$admin)                       # coastal points / islets missing from 1:50m polygons
if (any(miss)) {
  sf_use_s2(TRUE)                              # great-circle distances for the snapping step
  nn <- suppressMessages(st_nearest_feature(hit[miss, ], world))
  dd <- as.numeric(suppressMessages(st_distance(hit[miss, ], world[nn, ], by_element = TRUE)))
  sf_use_s2(FALSE)
  hit$admin[miss] <- ifelse(dd < 50000, world$admin[nn], NA)   # snap to nearest country within 50 km
}
u$country <- hit$admin
fr <- !is.na(u$country) & u$country == "France"
u$country[fr] <- ifelse(u$lat[fr] < 8, "French Guiana", "French Antilles")
nl <- !is.na(u$country) & u$country == "Netherlands"
u$country[nl] <- "Caribbean Netherlands"
gbif <- merge(gbif, u, by = c("lat", "lon"), all.x = TRUE, sort = FALSE)
cat("Records with no country within 50 km:", sum(is.na(gbif$country)), "\n")

mesoam <- c("Mexico", "Guatemala", "Belize", "Honduras", "El Salvador", "Nicaragua", "Costa Rica", "Panama")
carib  <- c("Anguilla", "Antigua and Barbuda", "Aruba", "Barbados", "British Virgin Islands", "Cayman Islands",
            "Cuba", "Curaçao", "Dominica", "Dominican Republic", "Grenada", "Haiti", "Jamaica", "Montserrat",
            "Puerto Rico", "Saint Barthelemy", "Saint Kitts and Nevis", "Saint Lucia", "Saint Martin",
            "Saint Vincent and the Grenadines", "Sint Maarten", "The Bahamas", "Turks and Caicos Islands",
            "United States Virgin Islands", "French Antilles", "Caribbean Netherlands")
east <- function(lat, lon) (lon > -50 & lat < -2) | (lon > -58 & lat < -12)
gbif$blk_country <- with(gbif, ifelse(is.na(country), NA,
  ifelse(country == "United States of America", "H",
  ifelse(country %in% mesoam, "E",
  ifelse(country %in% carib, "F",
  ifelse(country == "Trinidad and Tobago", "FG",
  ifelse(country == "Chile", "CL",
  ifelse(country %in% c("Paraguay", "Uruguay"), "B",
  ifelse(country == "Brazil", ifelse(east(lat, lon), "B", "NW"),
  ifelse(country == "Argentina", ifelse(lon > -58, "B", "NW"),
  ifelse(country %in% c("Colombia", "Venezuela", "Guyana", "Suriname", "French Guiana",
                        "Ecuador", "Peru", "Bolivia"), "NW", NA)))))))))))

# ---------------- (2) box method ----------------
us_border <- function(lon) {                    # approximate latitude of the US-Mexico border
  x <- c(-117.1, -114.8, -111.0, -108.2, -106.5, -104.5, -103.0, -102.5, -101.0, -100.5, -99.5, -99.0, -97.2)
  y <- c(  32.5,   32.5,   31.33,  31.33,  31.8,   29.5,   29.0,   29.8,   29.5,   28.7,  27.5,  26.4,  25.9)
  approx(x, y, xout = lon, rule = 2)$y
}
chile_east <- function(lat) {                   # approximate longitude of Chile's eastern border
  y <- c(-56, -52, -46, -40, -36, -33, -30, -27, -24, -21, -17.5)
  x <- c(-68.6, -70.0, -71.6, -71.6, -70.9, -70.0, -69.9, -68.5, -67.9, -68.3, -69.4)
  approx(y, x, xout = lat, rule = 2)$y
}
box_block <- function(lat, lon) {
  out <- rep("NW", length(lat))
  out[east(lat, lon)] <- "B"
  out[lat > 9.9 & lat <= 11.9 & lon > -62] <- "FG"
  out[lat > 7.2 & lon < -77.4] <- "E"
  out[(lon > -85 & lon < -74 & lat > 17.5 & lat < 23.4) | (lon > -79.3 & lat > 20 & lat < 27.5) |
      (lon >= -75 & lon < -64 & lat > 17.4) | (lon >= -64 & lat > 11.9)] <- "F"
  out[(lon < -97.2 & lat > us_border(lon)) | (lon >= -97.2 & lon <= -88 & lat > 25.9) |
      (lon > -88 & lon < -79.8 & lat > 24.4) | (lon >= -79.8 & lat > 27.5)] <- "H"
  out[lat < -17.5 & lon < chile_east(lat)] <- "CL"
  out
}
gbif$blk_box <- box_block(gbif$lat, gbif$lon)

cat("\nBox method (rows) versus country method (columns), all records:\n")
cm <- table(box = gbif$blk_box, country = gbif$blk_country, useNA = "ifany")
print(cm)
ok <- !is.na(gbif$blk_country)
cat(sprintf("Agreement: %.2f%% of %d records with a country\n",
            100 * mean(gbif$blk_box[ok] == gbif$blk_country[ok]), sum(ok)))

# ---------------- compare with coded ranges ----------------
d <- read.csv(file.path(bgb, "Brom_biogeo_557sp.csv"), colClasses = "character")
d <- d[!grepl("^Typha", d$species_name), ]
d$coded <- sapply(strsplit(d$range_ABCDEFGHIJK, ""), function(b) paste(LETTERS[1:11][b == "1"], collapse = ""))
d$binomial <- sapply(strsplit(sub("_(NC|SRR|ERR|BK|MZ|KR)[0-9]+$", "", d$species_name), "_"),
                     function(x) paste(x[1:2], collapse = " "))
area_block <- c(A = "NW", C = "NW", D = "NW", G = "NW", B = "B", E = "E", H = "H", F = "F", I = "CL", J = "CL", K = "CL")
gbif$loc <- paste(round(gbif$lat, 2), round(gbif$lon, 2))
by_sp <- split(gbif, gbif$species)

screen_one <- function(g, coded, col) {
  x <- g[[col]]
  n <- length(x)                                 # all records, including those with no country
  x <- x[!is.na(x)]
  cb <- unique(area_block[strsplit(coded, "")[[1]]])
  # Trinidad & Tobago counts as Caribbean if only F is coded, otherwise as northern South America
  x[x == "FG"] <- if ("F" %in% cb && !("NW" %in% cb)) "F" else "NW"
  tb <- table(x)
  fl <- character(0)
  for (b in names(tb)) {
    compatible <- b %in% cb || (b == "CL" && grepl("D", coded))      # the Chilean Andes are Andes
    if (!compatible && tb[[b]] / n >= 0.25 && tb[[b]] >= 5)
      fl <- c(fl, sprintf("UNCODED %s=%d%%", b, round(100 * tb[[b]] / n)))
  }
  if (n >= 20) for (b in cb) if (!(b %in% names(tb))) {
    if (b == "NW" && grepl("D", coded) && "CL" %in% names(tb)) next   # Andes satisfied by Chilean records
    fl <- c(fl, paste("EMPTY", b))
  }
  list(n = n, counts = paste(sprintf("%s:%d", names(tb), as.integer(tb))[order(-as.integer(tb))], collapse = " "),
       flags = paste(fl, collapse = "; "))
}

res <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
  g <- by_sp[[d$binomial[i]]]
  base <- data.frame(species = d$species_name[i], subfamily = d$subfamily[i], coded = d$coded[i],
                     n_records = if (is.null(g)) 0L else nrow(g),
                     n_localities = if (is.null(g)) 0L else length(unique(g$loc)), stringsAsFactors = FALSE)
  if (is.null(g) || nrow(g) < 3)
    return(cbind(base, status = if (is.null(g)) "no GBIF name match" else "2 or fewer records",
                 counts_country = "", flags_country = "", flags_country_unique_localities = "",
                 counts_box = "", flags_box = "", top_countries = ""))
  a <- screen_one(g, d$coded[i], "blk_country")
  b <- screen_one(g, d$coded[i], "blk_box")
  ul <- screen_one(g[!duplicated(g$loc), ], d$coded[i], "blk_country")
  tc <- sort(table(g$country), decreasing = TRUE)
  cbind(base, status = if (nrow(g) < 8) "screened (sparse: 3-7 records)" else "screened", counts_country = a$counts, flags_country = a$flags,
        flags_country_unique_localities = ul$flags, counts_box = b$counts, flags_box = b$flags,
        top_countries = paste(sprintf("%s %d", names(tc), as.integer(tc))[seq_len(min(6, length(tc)))], collapse = "; "))
}))
write.csv(res, file.path(bgb, "plastome_range_gbif_screen.csv"), row.names = FALSE)
cat("\nSpecies:", nrow(res), "| screened:", sum(res$status == "screened"),
    "| screened, sparse (3-7 records):", sum(grepl("sparse", res$status)),
    "| 2 or fewer records:", sum(res$status == "2 or fewer records"),
    "| no name match:", sum(res$status == "no GBIF name match"), "\n")
fl <- res[res$flags_country != "" | res$flags_box != "", ]
cat("Flagged by country method:", sum(res$flags_country != ""), "| by box method:", sum(res$flags_box != ""),
    "| by both:", sum(res$flags_country != "" & res$flags_box != ""), "\n\n")
print(fl[order(fl$species), c("species", "coded", "n_records", "n_localities", "counts_country",
                              "flags_country", "flags_country_unique_localities", "flags_box")],
      row.names = FALSE, right = FALSE)

# ---------------- finer checks inside South America (box based; rough) ----------------
sa <- c("Colombia", "Venezuela", "Guyana", "Suriname", "French Guiana", "Ecuador", "Peru", "Bolivia", "Brazil")
fine <- do.call(rbind, lapply(which(grepl("^screened", res$status)), function(i) {
  g <- by_sp[[d$binomial[i]]]; n <- nrow(g); c0 <- d$coded[i]
  guay <- mean(g$country %in% c("Guyana", "Suriname", "French Guiana") |
               (g$country %in% c("Venezuela", "Brazil", "Colombia") & g$lat > 1 & g$lat < 8.6 & g$lon > -67.5 & g$lon < -52))
  amaz <- mean(g$country %in% sa & g$lat > -12 & g$lat < 1 & g$lon > -72 & g$lon < -50)
  west <- mean(g$country %in% c("Ecuador", "Peru") | (g$country %in% "Colombia" & g$lon < -75 & g$lat < 5))
  ncst <- mean((g$country %in% c("Colombia", "Venezuela") & g$lat > 8.6) | g$country %in% "Trinidad and Tobago")
  f <- character(0)
  single <- nchar(c0) == 1
  if (grepl("A", c0) && guay == 0 && (n >= 15 || single)) f <- c(f, "A coded, no records in the Guayana region")
  if (!grepl("A", c0) && guay >= 0.4 && guay * n >= 5) f <- c(f, sprintf("A not coded, %d%% of records in the Guayana region", round(100 * guay)))
  if (grepl("C", c0) && amaz == 0 && (n >= 30 || single)) f <- c(f, "C coded, no records in the Amazon basin box")
  if (!grepl("C", c0) && amaz >= 0.5 && amaz * n >= 5) f <- c(f, sprintf("C not coded, %d%% of records in the Amazon basin box", round(100 * amaz)))
  if (!grepl("D", c0) && west >= 0.5 && west * n >= 5) f <- c(f, sprintf("D not coded, %d%% of records in Ecuador, Peru or SW Colombia", round(100 * west)))
  if (grepl("G", c0) && ncst == 0 && n >= 30) f <- c(f, "G coded, no records in northern Colombia, northern Venezuela or Trinidad & Tobago")
  only <- nchar(c0) == 1 && any(grepl(paste0("^", c0, " coded, no records"), f))
  if (!length(f)) return(NULL)
  data.frame(species = d$species_name[i], coded = c0, n_records = n, sparse = n < 8, finer_flags = paste(f, collapse = "; "),
             only_coded_area_has_no_records = only, presence_based = any(grepl("not coded", f)),
             top_countries = res$top_countries[i], stringsAsFactors = FALSE)
}))
write.csv(fine, file.path(bgb, "plastome_range_gbif_screen_finer_SouthAmerica.csv"), row.names = FALSE)
cat("\nFiner South America checks, flagged:", nrow(fine), "\n")
print(fine[, c(1:3, 5:7, 4)], row.names = FALSE, right = FALSE)

# ---------------- country detail for every flagged or low-record species ----------------
detail <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
  g <- by_sp[[d$binomial[i]]]
  if (is.null(g)) return(NULL)
  tc <- as.data.frame(table(country = ifelse(is.na(g$country), "(no country)", g$country)), stringsAsFactors = FALSE)
  data.frame(species = d$species_name[i], coded = d$coded[i], country = tc$country, n_records = tc$Freq)
}))
write.csv(detail[order(detail$species, -detail$n_records), ], file.path(bgb, "plastome_range_gbif_by_country.csv"), row.names = FALSE)
