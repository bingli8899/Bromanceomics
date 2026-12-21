# Monophyly of the sampled genera in the plastome ML tree, and a chi-squared test of whether
# Bromelioideae differs from the other subfamilies in the proportions of genera that are
# monophyletic, untested (one species sampled) or para-/polyphyletic.
# Run from the repository root:  Rscript scripts/05_phylogeny/monophyly_test.R
# Needs ape. Writes figures/genus_monophyly.csv.
#
# The Typha outgroups and the misidentified Pitcairnia punicea sample (a Puya) are removed
# first, as in the manuscript. Three tips labelled Vriesea are counted as Cipuropsis, the
# genus the manuscript uses for them. The original test was not saved as code; the last block
# repeats it on the counts printed in Table 1 (chi-squared = 2.01, P = 0.367).

library(ape)

tree <- read.tree("data/trees/plastome_ml_unpartitioned.treefile")
subfamilies <- read.csv("data/accessions/genus_to_subfamily.csv")

tree <- drop.tip(tree, grep("^Typha_|^Pitcairnia_punicea", tree$tip.label, value = TRUE))
genus <- sub("_.*", "", tree$tip.label)
genus[tree$tip.label %in% c("Vriesea_dubia", "Vriesea_elata", "Vriesea_zamorensis")] <- "Cipuropsis"

status <- sapply(sort(unique(genus)), function(g) {
  tips <- tree$tip.label[genus == g]
  if (length(tips) == 1) "untested"
  else if (is.monophyletic(tree, tips)) "monophyletic"
  else "para- or polyphyletic"
})
genera <- data.frame(genus = names(status), n_tips = as.vector(table(genus)[names(status)]),
                     status = unname(status))
genera$subfamily <- subfamilies$subfamily[match(genera$genus, subfamilies$genus)]
stopifnot(!any(is.na(genera$subfamily)))
genera$group <- ifelse(genera$subfamily == "Bromelioideae", "Bromelioideae", "other subfamilies")

dir.create("figures", showWarnings = FALSE)
write.csv(genera[order(genera$subfamily, genera$status, genera$genus), ],
          "figures/genus_monophyly.csv", row.names = FALSE)

levels_status <- c("monophyletic", "untested", "para- or polyphyletic")
counts <- table(genera$group, factor(genera$status, levels = levels_status))
cat("Genera in the tree:\n"); print(counts)
print(chisq.test(counts))

# Counts printed in Table 1 of the manuscript, for comparison with those above.
table1 <- matrix(c(11, 13, 12, 15, 8, 9), nrow = 2, byrow = TRUE,
                 dimnames = list(c("Bromelioideae", "other subfamilies"), levels_status))
cat("Counts in Table 1:\n"); print(table1)
print(chisq.test(table1))
