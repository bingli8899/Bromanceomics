# Stage 2 of the plastome biogeography input: revised ranges after the GBIF range check and
# Tom Givnish's review of the flagged cases (20 Nov 2026).
# Run from the repository root:  Rscript scripts/08_biogeography/ranges/build_revised_ranges.R
#
# Start:  data/biogeography/Brom_biogeo_557sp.csv (the stage-1 ranges, 11 areas A-K, with accession and
#         subfamily columns) and the stage-1 tree from prepare_biogeobears_input.R with the two Typha removed.
# Apply:  1. range changes listed in plastome_range_changes_from_Tom_review.csv
#            (Tom's spreadsheet: orange cells; Tom's Word review: Tables 1 and 2)
#         2. no tip is renamed (the yellow cells in Tom's spreadsheet are deliberately not applied; see below)
#         3. removal of Pitcairnia_punicea (the sequenced sample is a misidentified Puya)
# Write:  plastome_ranges_revised_554sp.csv (Appendix 5), plastome_beast_revised_554sp.tre and geography
#         files for 10, 9 and 7 areas (554 tips; no outgroups).

library(ape)
bgb <- "data/biogeography"
areas <- c("Guayana Shield", "Brazilian Shield", "Amazonia", "Andes", "Mesoamerica", "Caribbean",
           "Northern South America", "North America", "Atacama", "Central coastal Chile", "Juan Fernandez")

d <- read.csv(file.path(bgb, "Brom_biogeo_557sp.csv"), colClasses = "character")
d <- d[!grepl("^Typha", d$species_name), c("species_name", "accessionID", "subfamily", "range_ABCDEFGHIJK")]
names(d) <- c("tip", "accession", "subfamily", "code11")
letters_of <- function(code) sapply(strsplit(code, ""), function(b) paste(LETTERS[1:11][b == "1"], collapse = ""))
code_of <- function(let) sapply(strsplit(let, ""), function(x) paste(as.integer(LETTERS[1:11] %in% x), collapse = ""))
d$original_range <- letters_of(d$code11)
d$range <- d$original_range
d$change <- ""
tr <- read.tree(file.path(bgb, "all_plastid_genes_mcc_beast_rooted_uniqueTaxa.tre"))
tr <- drop.tip(tr, grep("^Typha", tr$tip.label, value = TRUE))
stopifnot(nrow(d) == 555, setequal(d$tip, tr$tip.label))

# ---- 1. range changes ----
ch <- read.csv(file.path(bgb, "plastome_range_changes_from_Tom_review.csv"), colClasses = "character")
stopifnot(!anyDuplicated(ch$species), all(ch$species %in% d$tip), all(grepl("^[A-K]+$", ch$new_range)))
for (i in seq_len(nrow(ch))) {
  j <- match(ch$species[i], d$tip)
  stopifnot(d$range[j] != ch$new_range[i])                       # every listed change must really change something
  d$range[j] <- ch$new_range[i]
  d$change[j] <- paste0("range ", d$original_range[j], " -> ", ch$new_range[i], " [", ch$source[i], "; ", ch$status[i], "]")
}
# proposals Tom rejected: confirm they are untouched
rej <- read.csv(file.path(bgb, "plastome_range_proposals_rejected_by_Tom.csv"), colClasses = "character")
stopifnot(all(d$range[match(rej$species, d$tip)] == rej$range_kept))

# ---- 2. tip names: NOT changed ----
# Tom's spreadsheet marks six species in yellow (rename to the GBIF synonym in column G). Decision (Bing, 20 Nov 2026):
# species names in the plastome tree stay as they are; only ranges are changed. Two of the six would also have
# duplicated an existing tip (Ananas_ananassoides -> Ananas comosus var. microstachys; Vriesea_warmingii ->
# Vriesea ensiformis), and in neither case are the two samples sister to each other in the tree.
renames <- character(0)
d$original_tip <- d$tip

# ---- 3. remove Pitcairnia punicea ----
drop <- "Pitcairnia_punicea"
stopifnot(drop %in% d$tip)
removed <- d[d$tip == drop, ]
d <- d[d$tip != drop, ]
tr <- drop.tip(tr, drop)

stopifnot(nrow(d) == 554, !anyDuplicated(d$tip), setequal(d$tip, tr$tip.label),
          is.rooted(tr), is.binary(tr), is.ultrametric(tr), all(tr$edge.length > 0))
d <- d[match(tr$tip.label, d$tip), ]
d$code11 <- code_of(d$range)
stopifnot(all(letters_of(d$code11) == d$range), !any(d$code11 == "00000000000"))

# ---- write the tree and the master table ----
write.tree(tr, file.path(bgb, "plastome_beast_revised_554sp.tre"), digits = 12)
out <- data.frame(tip = d$tip, original_tip = d$original_tip, accession = d$accession, subfamily = d$subfamily,
                  original_range = d$original_range, revised_range = d$range, code_11areas = d$code11,
                  revised_regions = sapply(strsplit(d$range, ""), function(x) paste(areas[match(x, LETTERS)], collapse = "; ")),
                  n_areas = nchar(d$range), change = d$change)
write.csv(out, file.path(bgb, "plastome_ranges_revised_554sp.csv"), row.names = FALSE)

# ---- area schemes: each new area is the union of original areas (same mappings as the earlier plastome runs) ----
schemes <- list(
  "10areas" = list(A = "A", B = "B", C = "C", D = "D", E = "E", F = "F", G = "G", H = "H", I = "I", J = c("J", "K")),
  "9areas"  = list(A = "A", B = "B", C = "C", D = "D", E = "E", F = "F", G = "G", H = "H", I = c("I", "J", "K")),
  "7areas"  = list(A = c("A", "B", "C", "G"), B = "D", C = "E", D = "F", E = "H", F = "I", G = c("J", "K")))
recode <- function(code11, scheme) {
  b <- setNames(strsplit(code11, "")[[1]] == "1", LETTERS[1:11])
  paste(as.integer(sapply(scheme, function(old) any(b[old]))), collapse = "")
}
for (sn in names(schemes)) {
  sc <- schemes[[sn]]
  codes <- sapply(d$code11, recode, scheme = sc)
  stopifnot(!any(grepl("^0+$", codes)))
  fn <- file.path(bgb, paste0("plastome_biogeobears_revised_554sp_", sn, ".txt"))
  writeLines(c(paste0(nrow(d), "\t", length(sc), "\t(", paste(names(sc), collapse = " "), ")"), paste(d$tip, codes, sep = "\t")), fn)
  occ <- colSums(do.call(rbind, strsplit(codes, "")) == "1")
  cat(sprintf("%-8s %s\n         species per area: %s | most areas for one species: %d\n", sn, fn,
              paste(names(sc), occ, sep = "=", collapse = " "), max(nchar(gsub("0", "", codes)))))
}
cat("tips:", Ntip(tr), "| root age:", round(max(node.depth.edgelength(tr)), 2), "Ma | range changes:", nrow(ch),
    "| renames:", length(renames), "| removed:", drop, "(", removed$original_range, ")\n")
