# Plastome vs nuclear clade ages: linear and quadratic regressions of nuclear on plastome
# ages, and a paired t-test of the stem-age differences.
# Run from the repository root:  Rscript scripts/06_dating/compare_plastome_nuclear_ages.R
#
# Ages are the rounded posterior-mean ages of Table 2 (Ma), taken from the plastome and
# nuclear birth-death MCC trees by summarize_node_ages.R. The original calculation was not
# saved as code; this script reproduces the numbers in the Results.
#
# Puyoideae is paraphyletic in the plastome tree. Its central Chilean clade (Puyoideae 1,
# stem 15.1) and its other clade (Puyoideae 2, stem 15.4) are both listed in Table 2. The
# regressions use Puyoideae 2; the reported t-test used Puyoideae 1, so both are printed.

subfamilies <- c("Brocchinioideae", "Lindmanioideae", "Navioideae", "Hechtioideae",
                 "Tillandsioideae", "Pitcairnioideae", "Puyoideae", "Bromelioideae")
stem_plastome <- c(25.1, 22.6, 21.2, 20.6, 20.6, 18.3, 15.4, 15.1)   # Puyoideae 2
stem_nuclear  <- c(22.2, 16.8, 13.0, 14.7, 13.8, 11.0, 10.0, 10.0)
names(stem_plastome) <- names(stem_nuclear) <- subfamilies

# Crown ages present in both trees (Lindmanioideae has one species in each tree, and
# Navioideae one species in the plastome tree, so they have no crown in both)
crown_clades   <- c("Bromeliaceae", "Brocchinioideae", "Hechtioideae", "Tillandsioideae",
                    "Pitcairnioideae", "Puyoideae", "Bromelioideae")
crown_plastome <- c(25.1, 18.2, 14.0, 20.0, 15.7, 3.9, 13.6)        # Puyoideae 2
crown_nuclear  <- c(22.2, 11.0, 9.4, 10.6, 10.0, 2.6, 5.3)

bromeliaceae_stem <- c(plastome = 99.6, nuclear = 99.8)

overall_p <- function(fit) {
  f <- summary(fit)$fstatistic
  unname(pf(f[1], f[2], f[3], lower.tail = FALSE))
}
report <- function(label, x, y) {
  lin <- lm(y ~ x)
  cat(sprintf("%s (n = %d)\n  linear:    nuclear = %.2f * plastome %+.2f, r2 = %.3f, P = %.2g, %d d.f.\n",
              label, length(x), coef(lin)[2], coef(lin)[1], summary(lin)$r.squared,
              overall_p(lin), lin$df.residual))
  if (length(x) > 4) {
    quad <- lm(y ~ x + I(x^2))
    cat(sprintf("  quadratic: nuclear = %.3f * plastome^2 %+.2f * plastome %+.2f, r2 = %.3f, P = %.2g, %d d.f.\n",
                coef(quad)[3], coef(quad)[2], coef(quad)[1], summary(quad)$r.squared,
                overall_p(quad), quad$df.residual))
  }
}

report("Stem ages of the eight subfamilies", stem_plastome, stem_nuclear)
report("Crown ages (Bromeliaceae and subfamilies)", crown_plastome, crown_nuclear)
report("Stem and crown ages together", c(stem_plastome, crown_plastome), c(stem_nuclear, crown_nuclear))

paired <- function(label, puyoideae_stem) {
  p <- c(replace(stem_plastome, "Puyoideae", puyoideae_stem), bromeliaceae_stem["plastome"])
  n <- c(stem_nuclear, bromeliaceae_stem["nuclear"])
  d <- p - n
  tt <- t.test(p, n, paired = TRUE)
  cat(sprintf("Paired t-test, stems of subfamilies and Bromeliaceae, %s: difference %.1f +/- %.1f My (mean +/- s.d.), t = %.2f, %d d.f., P = %.3g\n",
              label, mean(d), sd(d), tt$statistic, tt$parameter, tt$p.value))
}
paired("Puyoideae 1 stem (as reported)", 15.1)
paired("Puyoideae 2 stem (as in the regressions)", 15.4)
