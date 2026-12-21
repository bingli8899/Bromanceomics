# Prepare BioGeoBEARS inputs for the nuclear BEAST chronogram (28 taxa, 26 without Typha).
# Run from the repository root:  Rscript scripts/08_biogeography/prepare_nuclear_biogeobears.R
#
# Outputs (data/biogeography/):
#   nuclear_biogeo_28sp.csv                    range table with the source of every range
#   nuclear_beast_28sp.tre / _noTypha.tre      Newick chronograms, BioGeoBEARS-safe tip names
#   nuclear_biogeobears_28sp_<N>areas.txt and nuclear_biogeobears_28sp_noTypha_<N>areas.txt
#                                              PHYLIP geography files for N = 11, 10, 9 and 7 areas
#   nuclear_biogeobears_area_schemes.csv       what each letter means in each scheme

library(ape)

out_dir  <- "data/biogeography"
tree_in  <- "data/figshare_upload/nuclear/07_nuclear_BEAST_chronogram_28taxa_annotated.nexus"
csv_557  <- file.path(out_dir, "Brom_biogeo_557sp.csv")
csv_raw  <- file.path(out_dir, "Brom_biogeo.csv")

areas <- c("Guayana_Shield", "Brazilian_Shield", "Amazonia", "Andes", "Central_America",
           "Caribbean", "Northern_South_America", "North_America", "Atacama",
           "Coastal_Chile", "Juan_Fernandez")

# Same name cleaning as prepare_biogeobears_input.R: spaces -> "_", drop "." and parentheses
clean_name <- function(x) gsub("[.()']", "", gsub(" ", "_", x))

# ---- tree ----
tr <- read.nexus(tree_in)
tr$tip.label <- clean_name(tr$tip.label)
stopifnot(Ntip(tr) == 28, is.rooted(tr), is.binary(tr), is.ultrametric(tr),
          all(tr$edge.length > 0), !anyDuplicated(tr$tip.label))

# ---- ranges: source 1, the 557-species plastome table ----
d557 <- read.csv(csv_557, colClasses = "character")
d557$species_name[d557$species_name == "Puya_raimondii_NC062148"] <- "Puya_raimondii"
r557 <- setNames(d557$range_ABCDEFGHIJK, d557$species_name)

# ---- ranges: source 2, the raw table (species pruned from the 557-tip plastome tree) ----
raw <- read.csv(text = gsub("\r", "\n", readChar(csv_raw, file.info(csv_raw)$size)),
                header = FALSE, skip = 2, colClasses = "character")
# V3 = species; V6:V15 = Guyana S ... c coastal Chile; V16 = West Afr (unused); V17 = Juan Fernandez
raw_range <- apply(raw[, c(6:15, 17)], 1, function(x) paste(as.integer(x %in% "1"), collapse = ""))
rraw <- setNames(raw_range, clean_name(sub(" \\(.*\\)$", "", raw$V3)))
rraw <- rraw[rraw != "00000000000"]

# ---- corrections to ranges taken from the source tables (see nuclear_range_change_log.csv) ----
# Vriesea vagans: raw table says Central America (E); Tom (email, 2026-11-14): Brazilian Shield only (B).
corrections <- c(Vriesea_vagans = "01000000000")

# ---- ranges: source 3, taxa absent from both tables ----
# Coded from congeners in Brom_biogeo.csv, then reviewed by Tom (email, 2026-11-12):
# all accepted except Dyckia remotiflora, changed from B to BC (a few GBIF records in Amazonia).
proposed <- c(
  Hechtia_lundelliorum          = "00001000000",  # E
  Navia_splendens               = "10000000000",  # A
  Dyckia_leptostachya           = "01000000000",  # B
  Dyckia_remotiflora            = "01100000000",  # BC
  Fosterella_spectabilis        = "00010000000",  # D
  Ananas_comosus_var_bracteatus = "01000000000"   # B
)

tab <- data.frame(species_name = tr$tip.label, stringsAsFactors = FALSE)
tab$range_ABCDEFGHIJK <- NA_character_
tab$range_source <- NA_character_
for (i in seq_len(nrow(tab))) {
  s <- tab$species_name[i]
  if (s %in% names(r557)) {
    tab[i, 2:3] <- c(r557[[s]], "Brom_biogeo_557sp.csv")
  } else if (s %in% names(rraw)) {
    stopifnot(length(unique(rraw[names(rraw) == s])) == 1)
    tab[i, 2:3] <- c(rraw[[s]], "Brom_biogeo.csv")
    if (s %in% names(corrections))
      tab[i, 2:3] <- c(corrections[[s]], "Brom_biogeo.csv_corrected_by_Tom")
  } else if (s %in% names(proposed)) {
    tab[i, 2:3] <- c(proposed[[s]], "coded_for_nuclear_tree_reviewed_by_Tom")
  }
}
stopifnot(!anyNA(tab$range_ABCDEFGHIJK), all(nchar(tab$range_ABCDEFGHIJK) == 11),
          !any(tab$range_ABCDEFGHIJK == "00000000000"))

bits <- do.call(rbind, strsplit(tab$range_ABCDEFGHIJK, ""))
colnames(bits) <- areas
tab <- cbind(tab, bits)
tab$n_areas <- rowSums(bits == "1")
write.csv(tab, file.path(out_dir, "nuclear_biogeo_28sp.csv"), row.names = FALSE, quote = FALSE)

# ---- write tree + geography file pairs ----
# Area schemes. Each new area is the union of one or more of the 11 original areas (A-K).
# The 9- and 7-area mappings were verified against the plastome geography files actually used
# (BGB_DEC+J_9areas/geog.data and Brom_biogeobears_7areas_cutTypha.txt); the 10-area scheme follows
# the manuscript Methods (Juan Fernandez recoded as central coastal Chile).
schemes <- list(
  "11areas" = list(A = "A", B = "B", C = "C", D = "D", E = "E", F = "F", G = "G", H = "H", I = "I", J = "J", K = "K"),
  "10areas" = list(A = "A", B = "B", C = "C", D = "D", E = "E", F = "F", G = "G", H = "H", I = "I", J = c("J", "K")),
  "9areas"  = list(A = "A", B = "B", C = "C", D = "D", E = "E", F = "F", G = "G", H = "H", I = c("I", "J", "K")),
  "7areas"  = list(A = c("A", "B", "C", "G"), B = "D", C = "E", D = "F", E = "H", F = "I", G = c("J", "K"))
)
area_names <- setNames(gsub("_", " ", areas), LETTERS[1:11])
recode <- function(code11, scheme) {
  b <- setNames(strsplit(code11, "")[[1]] == "1", LETTERS[1:11])
  paste(as.integer(sapply(scheme, function(old) any(b[old]))), collapse = "")
}

write_tree <- function(phy, tag) {
  trfn <- file.path(out_dir, paste0("nuclear_beast_", tag, ".tre"))
  write.tree(phy, trfn, digits = 12)
  chk <- read.tree(trfn)
  stopifnot(is.ultrametric(chk), is.binary(chk), is.rooted(chk))
  cat(sprintf("tree %s: %d tips, root age %.2f Ma -> %s\n", tag, Ntip(phy), max(node.depth.edgelength(phy)), trfn))
}
write_geog <- function(phy, tag, sname) {
  sc <- schemes[[sname]]
  g <- tab[match(phy$tip.label, tab$species_name), ]
  codes <- sapply(g$range_ABCDEFGHIJK, recode, scheme = sc)
  stopifnot(!any(grepl("^0+$", codes)))
  gfn <- file.path(out_dir, paste0("nuclear_biogeobears_", tag, "_", sname, ".txt"))
  writeLines(c(paste0(Ntip(phy), "\t", length(sc), "\t(", paste(names(sc), collapse = " "), ")"),
               paste(g$species_name, codes, sep = "\t")), gfn)
  occ <- colSums(do.call(rbind, strsplit(codes, "")) == "1")
  cat(sprintf("  %-8s %s | taxa per area: %s\n", sname, gfn, paste(names(sc), occ, sep = "=", collapse = " ")))
}
tr_no <- drop.tip(tr, grep("^Typha_", tr$tip.label, value = TRUE))
write_tree(tr, "28sp"); write_tree(tr_no, "28sp_noTypha")
for (sn in names(schemes)) { write_geog(tr, "28sp", sn); write_geog(tr_no, "28sp_noTypha", sn) }

# legend: what each letter means in each scheme
leg <- do.call(rbind, lapply(names(schemes), function(sn) data.frame(
  scheme = sn, letter = names(schemes[[sn]]),
  original_areas = sapply(schemes[[sn]], paste, collapse = "+"),
  area = sapply(schemes[[sn]], function(o) paste(area_names[o], collapse = " + ")))))
write.csv(leg, file.path(out_dir, "nuclear_biogeobears_area_schemes.csv"), row.names = FALSE)

# ---- readable summary table ----
bm <- bits == "1"
summ <- data.frame(
  species = tab$species_name,
  area_letters = apply(bm, 1, function(b) paste(LETTERS[seq_along(areas)][b], collapse = "")),
  range_code_ABCDEFGHIJK = tab$range_ABCDEFGHIJK,
  regions = apply(bm, 1, function(b) paste(gsub("_", " ", areas)[b], collapse = "; ")),
  outgroup = ifelse(grepl("^Typha_", tab$species_name), "yes", "no"),
  range_source = tab$range_source)
write.csv(summ[order(summ$outgroup, summ$species), ],
          file.path(out_dir, "nuclear_28taxa_regions.csv"), row.names = FALSE)

print(tab[, c("species_name", "range_ABCDEFGHIJK", "range_source", "n_areas")], row.names = FALSE)
