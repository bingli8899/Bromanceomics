# Coordinate-level checks for the GBIF download, done once per unique coordinate pair.
# Run from the repository root:  Rscript scripts/08_biogeography/sampling/03_flag_coordinates.R
# Input : data/gbif/0036970-260226173443078.csv (read only; GBIF download 10.15468/dl.7ff836)
#         data/tdwg/level3.geojson (TDWG WGSRPD level-3 "botanical countries",
#         https://github.com/tdwg/wgsrpd, the units WCVP uses for distributions)
# Output: data/biogeography/sampling/coord_flags.tsv  (one row per unique coordinate pair)
#   zero      latitude or longitude exactly 0, or |lat| = |lon| (CoordinateCleaner cc_zero / cc_equ logic)
#   centroid  within 1 km of a country or province centroid (CoordinateCleaner::cc_cen, default buffer)
#   capital   within 10 km of a country capital (CoordinateCleaner::cc_cap, default buffer)  [reported, not used to drop]
#   inst      within 5 km of a botanical garden, herbarium, museum, university ... (CoordinateCleaner::institutions;
#             same 5 km rule as scripts/08_biogeography/ranges/screen_ranges_against_area_map.py)
#   l3        TDWG level-3 code of the polygon containing the point; points on no polygon are snapped to the
#             nearest polygon if it is within 20 km (l3_snapped = TRUE), else NA
suppressMessages({library(sf); library(CoordinateCleaner); library(data.table)})
out <- "data/biogeography/sampling/"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
g <- fread("data/gbif/0036970-260226173443078.csv", sep = "\t", quote = "")
cat("records read:", nrow(g), "\n")
u <- unique(g[is.finite(decimallatitude) & is.finite(decimallongitude), .(lat = decimallatitude, lon = decimallongitude)])
cat("unique coordinate pairs:", nrow(u), "\n")
cat("coordinate range: lat", range(u$lat), "lon", range(u$lon), "\n")
u[, zero := lat == 0 | lon == 0 | abs(lat) == abs(lon)]
df <- as.data.frame(u[, .(decimalLongitude = lon, decimalLatitude = lat)]); df$species <- "x"
u[, centroid := !cc_cen(df, value = "flagged", verbose = FALSE)]
u[, capital  := !cc_cap(df, value = "flagged", verbose = FALSE)]
u[, inst     := !cc_inst(df, buffer = 5000, value = "flagged", verbose = FALSE)]
sf_use_s2(FALSE)
tdwg <- st_make_valid(st_read("data/tdwg/level3.geojson", quiet = TRUE))
pts <- st_as_sf(u, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
hit <- suppressMessages(st_join(pts, tdwg[, "LEVEL3_COD"], join = st_intersects, left = TRUE))
hit <- hit[!duplicated(st_drop_geometry(hit)[, c("lat", "lon")]), ]
stopifnot(nrow(hit) == nrow(u), all(hit$lat == u$lat), all(hit$lon == u$lon))
u[, l3 := hit$LEVEL3_COD]; u[, l3_snapped := FALSE]
miss <- which(is.na(u$l3)); cat("points on no level-3 polygon:", length(miss), "\n")
if (length(miss)) {                      # planar nearest polygon, then great-circle (haversine) distance to it
  nn <- suppressMessages(st_nearest_feature(pts[miss, ], tdwg))
  ln <- suppressMessages(st_nearest_points(pts[miss, ], tdwg[nn, ], pairwise = TRUE))
  xy <- st_coordinates(ln); a <- xy[seq(1, nrow(xy), 2), , drop = FALSE]; b <- xy[seq(2, nrow(xy), 2), , drop = FALSE]
  rad <- pi / 180
  h <- sin((b[, 2] - a[, 2]) * rad / 2)^2 + cos(a[, 2] * rad) * cos(b[, 2] * rad) * sin((b[, 1] - a[, 1]) * rad / 2)^2
  dd <- 2 * 6371008.8 * asin(pmin(1, sqrt(h)))
  ok <- dd <= 20000
  u[miss[ok], `:=`(l3 = tdwg$LEVEL3_COD[nn[ok]], l3_snapped = TRUE)]
  cat("  snapped to a polygon within 20 km:", sum(ok), "| left without a level-3 unit:", sum(!ok), "\n")
}
fwrite(u, paste0(out, "coord_flags.tsv"), sep = "\t")
print(colSums(u[, .(zero, centroid, capital, inst, no_l3 = is.na(l3), l3_snapped)]))
print(sessionInfo()$otherPkgs$CoordinateCleaner$Version)
