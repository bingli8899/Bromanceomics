# 8. Biogeography

Needs R with BioGeoBEARS. Run from the repository root.

```bash
Rscript scripts/08_biogeography/prepare_biogeobears_input.R
Rscript scripts/08_biogeography/run_biogeobears.R
```

| File | Purpose |
|---|---|
| `prepare_biogeobears_input.R` | prunes the dated plastome tree to one tip per identified species (no hybrids, no unidentified samples) and writes the tree and the area matrix in BioGeoBEARS format |
| `run_biogeobears.R` | fits DEC, DIVALIKE and BAYAREALIKE with and without +J and compares them by AIC / AICc. Based on the BioGeoBEARS example script |

The area matrix comes from `data/biogeography/Brom_biogeo.csv` (Appendix 5).
Preparation removes the misidentified *Pitcairnia punicea* sample and combines
Atacama, coastal Chile and Juan Fernandez into the ninth area. Results are written
to `data/biogeography/results/`.

Run `scripts/09_figures/plot_plastome_chronogram.R` first to write the renamed,
annotated tree used by the preparation script. The input CSV and tree must use
the original taxon names expected by that script.

Scripts for the GBIF range check, regional representativeness test, PhyBEARS,
stochastic mapping, and the seven-area, nuclear and time-stratified BioGeoBEARS
analyses are not included here.
