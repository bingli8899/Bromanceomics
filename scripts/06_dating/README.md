# 6. Divergence times

Needs phyx, SortaDate and BEAST 2.7.7.

```bash
# nuclear: pick the 100 most clock-like loci
SORTADATE=/path/to/SortaDate/src bash scripts/06_dating/sortadate.sh trimmed_loci nuclear_trees/nuclear_wastral.tre trimmed_loci SRR15233976 100
```

The BEAST XML files were set up in BEAUti and are not kept here because they contain the
alignments. No XML is kept locally either, but BEAST copies the model into the header of
each trace log, so the nuclear settings can be read from `nuclear_2hec_birthdeath.log`
(final run) and `nuclear_2hec_yule.log` (Yule comparison):

| Setting | Nuclear run (from the log header) |
|---|---|
| data | the 100 SortaDate loci, one partition |
| tree prior | birth-death (`BirthDeathGernhard08Model`); no sampling proportion is given, so BEAST assumes complete sampling (rho = 1) |
| topology | fixed to the nuclear ML tree with a `MultiMonophyleticConstraint` on all 28 tips |
| calibrations | Bromeliaceae crown Normal(19.0, 2.0); stem (`useOriginate`) Normal(100.0, 1.0) |
| site model | GTR, estimated base frequencies, Gamma with 4 categories, invariant-site proportion fixed at 0.01 |
| clock | uncorrelated lognormal relaxed clock |
| chain | 100 million states, sampled every 1,000 (from the length of the log) |
| ESS, 10% burn-in | lowest 978 (birth-death) and 998 (Yule), from `beast_ess.py` |

The Yule run differs only in its tree prior. Mean node heights of the final nuclear MCC
(`nuclear_BirthDeath_beast.tree`, crown 22.15 My) match the ages in the manuscript; the
TreeAnnotator command itself was not recorded.

For the plastome run (all plastid exons, 586 sequences, topology fixed to the ML tree) no XML,
log or trees file is kept locally, so its priors, sampling proportion, chain length, burn-in
and ESS cannot be checked here. Its annotated MCC tree (586 tips, mean and median heights with
95% HPD) has a crown age of 25.1 My and a root of 99.6 My.

An older nuclear XML used crown 19.1 +/- 3.4 My and stem 100 +/- 5.2 My.

```bash
beast -threads 16 nuclear.xml
treeannotator -burnin 10 nuclear.trees nuclear_beast_mcc.tree
```

## Node ages and the plastome-nuclear comparison

```bash
Rscript scripts/06_dating/summarize_node_ages.R            # after scripts/09_figures/plot_plastome_chronogram.R
Rscript scripts/06_dating/compare_plastome_nuclear_ages.R
python scripts/06_dating/beast_ess.py nuclear.log --burnin 0.1
```

| File | Purpose |
|---|---|
| `summarize_node_ages.R` | crown and stem ages with 95% HPD of the clades in Table 2, from both MCC trees |
| `compare_plastome_nuclear_ages.R` | regressions of nuclear on plastome stem and crown ages and the paired t-test of stem ages |
| `beast_ess.py` | ESS of every parameter in a BEAST trace log after burn-in |

`compare_plastome_nuclear_ages.R` uses the ages of Table 2 and reproduces the regressions
and t-test of the Results; the original calculation was not saved as code. The regressions
use the stem of Puyoideae 2 (15.4 My), the reported t-test the stem of Puyoideae 1
(15.1 My); the script prints both (P = 2.67e-4 and 2.56e-4).

There is no local copy of the original SortaDate commands, so the ranking order and
outgroup handling in `sortadate.sh` have not been checked against the run that chose the
100 loci.
