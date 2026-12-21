# 6. Divergence times

Needs phyx, SortaDate and BEAST 2.7.7.

```bash
# nuclear: pick the 100 most clock-like loci
SORTADATE=/path/to/SortaDate/src bash scripts/06_dating/sortadate.sh trimmed_loci nuclear_trees/nuclear_wastral.tre trimmed_loci SRR15233976 100
```

The BEAST XML files were set up in BEAUti and are not kept here because they contain the
alignments. The manuscript describes the following settings:

- data: the 100 selected nuclear loci, or all plastid exons
- site model GTR + Gamma (4 categories), estimated base frequencies
- relaxed clock, birth-death tree prior
- topology fixed to the ML tree (rooted, branch lengths and support removed)
- calibrations (normal priors): Bromeliaceae crown 19.0 +/- 2.0 My, stem 100 +/- 1.0 My
- at least 100 million generations, 10% burn-in; the manuscript reports ESS > 200

The final nuclear birth-death XML has the priors above, 100 million generations,
and an invariant-site proportion fixed at 0.01.
An older XML uses crown 19.1 +/- 3.4 My and stem 100 +/- 5.2 My; a separate trial
uses a Yule prior. Burn-in and ESS need to be checked from the run summaries.

```bash
beast -threads 16 nuclear.xml
treeannotator -burnin 10 nuclear.trees nuclear_beast_mcc.tree
```
