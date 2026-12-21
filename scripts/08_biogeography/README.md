# 8. Biogeography

Run R and Python scripts from the repository root unless stated otherwise. Inputs and outputs
are under `data/` (not tracked); see `data/README.md`.

Area letters, 11-area coding: A Guayana Shield, B Brazilian Shield, C Amazonia, D Andes,
E Mesoamerica, F Caribbean, G Northern South America, H North America, I Atacama,
J central coastal Chile, K Juan Fernandez Islands.

## 1. Range matrix and tree

```bash
Rscript scripts/09_figures/plot_plastome_chronogram.R          # writes data/trees/plastome_beast_mcc_renamed.nexus
Rscript scripts/08_biogeography/prepare_biogeobears_input.R      # stage 1: 557 tips, 11 areas
# GBIF range check (section 2) and review of the flagged cases, then
Rscript scripts/08_biogeography/ranges/build_revised_ranges.R    # stage 2: 554 tips; 10, 9 and 7 areas
Rscript scripts/08_biogeography/prepare_nuclear_biogeobears.R    # nuclear trees and 11-area ranges
```

| File | Purpose |
|---|---|
| `prepare_biogeobears_input.R` | keeps one tip per identified species in the dated plastome tree (no hybrids, unidentified samples or reference-biased assemblies; duplicate accessions collapsed when monophyletic, otherwise the better assembly kept) and writes `Brom_biogeobears.txt` and `all_plastid_genes_mcc_beast_rooted_uniqueTaxa.tre` (557 tips with *Typha*, areas A-K) from the hand-coded `Brom_biogeo.csv` |
| `ranges/build_revised_ranges.R` | drops *Typha* and the misidentified *Pitcairnia punicea*, applies the range changes accepted in the review (`plastome_range_changes_from_Tom_review.csv`; rejected proposals are checked to be untouched), and writes `plastome_ranges_revised_554sp.csv` (Appendix 5), `plastome_beast_revised_554sp.tre` and `plastome_biogeobears_revised_554sp_{10,9,7}areas.txt` |
| `prepare_nuclear_biogeobears.R` | nuclear BEAST tree with and without *Typha* and the 11-area ranges of the 28 samples |

Area schemes in stage 2: 10 areas = J + K merged; 9 areas = I + J + K merged; 7 areas =
A + B + C + G ("eastern South America"), D, E, F, H, I, J + K. The final plastome tree has
554 tips and no outgroups.

Stage 2 reads `Brom_biogeo_557sp.csv`, which holds the stage-1 ranges with accession and
subfamily columns; the script that added those columns was not kept. Its ranges are identical
to `Brom_biogeobears.txt`, and dropping *Typha* from the stage-1 tree gives exactly the
555-tip tree used before.

## 2. GBIF range check (Appendix 4.2)

```bash
python3 scripts/08_biogeography/ranges/screen_ranges_against_area_map.py
Rscript scripts/08_biogeography/ranges/screen_ranges_by_country.R
python3 scripts/08_biogeography/ranges/build_range_review_workbook.py   # needs openpyxl
```

| File | Purpose |
|---|---|
| `screen_ranges_against_area_map.py` | places every GBIF record on the area map of Fig. 3 (georeferenced image `biogeographic_areas_map.png`), drops records within 5 km of an institution, and flags species: OUTSIDE (at least 25% and at least 4 records farther than 7 px, about 110 km, from every coded area), CLUSTER (10 or more records in one uncoded area), EMPTY (a coded area with no record, for species with 20 or more records). Species with fewer than 3 records are not tested. Writes the screen table and the filtered records |
| `screen_ranges_by_country.R` | cross-check by Natural Earth country polygons and coarse latitude/longitude blocks |
| `build_range_review_workbook.py` | review workbook and candidate list for the flagged species; the proposals and reasons are written in the script, every count is read from the screens |

GBIF download: 10.15468/dl.7ff836 (key 0036970-260226173443078, 489,182 records; query in
`data/gbif/filter.json`). After the institution filter 454,480 records remain, and 75 more
fall outside the map. The decisions on the flagged cases were made by T. Givnish and are
recorded in `plastome_range_changes_from_Tom_review.csv` and
`plastome_range_proposals_rejected_by_Tom.csv`; that step is manual.

Appendix 4.2 refers to the CoordinateCleaner gazetteer. The screen used only its institution
list (`institutions_reference.csv`) with the 5 km rule; the centroid and zero-coordinate tests
were used only in the sampling analysis below. The georeference constants of the map image
and the institution list were produced outside these scripts.

## 3. Regional representativeness (Appendix 4.3, Appendix 6)

```bash
python3 -I scripts/08_biogeography/sampling/01_sampled_counts.py
python3 -I scripts/08_biogeography/sampling/02_extract_wcvp_bromeliaceae.py
Rscript scripts/08_biogeography/sampling/03_flag_coordinates.R
python3 -I scripts/08_biogeography/sampling/04_sampling_by_area.py
python3 -I scripts/08_biogeography/sampling/05_regressions.py
```

| File | Purpose |
|---|---|
| `01_sampled_counts.py` | sampled species per area from the range matrices |
| `02_extract_wcvp_bromeliaceae.py` | Bromeliaceae names and distributions from the WCVP download |
| `03_flag_coordinates.R` | CoordinateCleaner centroid (1 km), capital and institution (5 km) tests and zero coordinates, once per unique coordinate; TDWG level-3 unit of each point (snapped within 20 km) |
| `04_sampling_by_area.py` | species per area for all Bromeliaceae: GBIF localities on the area map (present when an area holds at least 5% and at least 2 of a species' localities, or at least 10), WCVP botanical countries for species without records; permutation (20,000 draws, seed 20261214) and chi-square tests |
| `05_regressions.py` | linear and power-law regressions of the sampled share of species occurrences on the family-wide share, over the nine areas of Appendix 6 |

Needs CoordinateCleaner, sf and data.table (R) and numpy, scipy and pillow (Python).
`05_regressions.py` reproduces Appendix 6 (linear r2 = 0.879, P = 1.9e-4; power law
r2 = 0.879, P = 1.9e-4; 7 d.f.). The original calculation was not saved as code; this script
was written to match it. The sampling fractions and permutation tests of
`04_sampling_by_area.py` are not reported in the manuscript.

## 4. Model runs (N. J. Matzke)

The BioGeoBEARS and PhyBEARS analyses were run by Nicholas Matzke with the scripts in
`biogeobears/` and `phybears/`. Each run was made in its own folder holding the tree as
`tree.newick` and the range file as `geog.data`:

```bash
mkdir -p runs/BGB_6models_9areas && cd runs/BGB_6models_9areas
cp ../../data/biogeography/plastome_beast_revised_554sp.tre tree.newick
cp ../../data/biogeography/plastome_biogeobears_revised_554sp_9areas.txt geog.data
Rscript ../../scripts/08_biogeography/biogeobears/bgb_6models.R
```

There were two rounds of runs. The July-August 2026 runs used the 555-tip tree (with
*P. punicea*, without *Typha*) and the ranges before the review; their inputs are in
`data/biogeography/runs_2026-07/`. The December 2026 runs used the 554-tip files of stage 2.
The manuscript reports results from both:

| Analysis | Script | Round, tree | Settings | Manuscript |
|---|---|---|---|---|
| 10 areas, PhyBEARS DEC and DEC+J with Yule, BD, B=D and B+e=D | `phybears/*.jl` | July, 555 tips | max range 10; NLopt LN_BOBYQA, `ftol_abs = 0.001`; bounds from the model object (d and e 1e-12 to 5, j 1e-5 to 3, birth and death 0 to 2); Yule models fix the birth rate at (internal nodes - 1) / tree length and death at 0 and optimise the BioGeoBEARS lnL; the others optimise the full SSE lnL; B=D sets `deathRate` to `birthRate`, B+e=D sets it to `e` and drops the null range | Table 4, Fig. S4 |
| 10 areas, DEC and DEC+J with Yule | the two Yule scripts | December, 554 tips | as above | not reported (lnL -2551.97 and -2551.06) |
| 9, 10 and 7 areas, six models | `biogeobears/bgb_6models.R` | December, 554 tips | max range 9 (10 and 7 for the other schemes); `include_null_range = TRUE`; optimx (bobyqa); `force_sparse = FALSE`; ML only | Table 5 (9 areas) |
| nuclear tree, six models | `biogeobears/bgb_6models.R` | December, 26 and 28 tips | 11 areas, max range 7 | Results, nuclear analysis |
| 7 and 9 areas, DEC+J with stochastic mapping | `biogeobears/bgb_decj_bsm_{7,9}areas.R` | July, 555 tips | max range 7 or 9; `runBSM` with 200 maps, `seedval = 12345`; event counts with `count_ana_clado_events` | Table 6, Fig. 7 (9 areas), Fig. S6 (7 areas) |
| 9 areas, DEC+J, single-area root | `biogeobears/bgb_decj_9areas_root1area.R` | July, 555 tips | root prior 1 for every single-area range and 0 otherwise (`fixnode`, `fixlikes`) | Fig. S8 |
| as above, time-stratified | `biogeobears/bgb_decj_9areas_root1area_time_stratified.R` with `time_strata/` | July, 555 tips | periods 0-20 and 20-200 Ma (`timeperiods.txt`); dispersal multiplier 0 between Guayana Shield, Andes and Mesoamerica before 20 Ma and 1 otherwise; w fixed at 1 | Fig. S7 |

For the nuclear runs the six-model script differs only in `max_range_size` and file names;
for the 7- and 10-area plastome runs only in `max_range_size` and the number of cores. The
time-stratified run needs `timeperiods.txt` and `manual_dispersal_multipliers_01_to_20mya.txt`
in its folder. The PhyBEARS scripts need PhyBEARS.jl, NLopt and RCall, and `sourceall()`
loads the R helpers in the `Rsrc/` folder of a PhyBEARS.jl clone.

What the saved outputs show:

- Table 4 matches the July PhyBEARS runs in every lnL. j for DEC+J+B=D and DEC+J+B+e=D is at
  its lower bound, 1e-5 (the table shows 0.0001), and the parameter lower bounds are 1e-12
  and 1e-5, not 0 as the Methods say.
- Five rows of Table 5 match the December 9-area runs. The BAYAREALIKE+J row is from an
  earlier run on the 557-tip tree with *Typha*; the December BAYAREALIKE+J run had not
  finished.
- The nuclear model weights, tests and crown-range probabilities match the December runs.
- No saved output reproduces the stochastic-mapping totals (296.3 and 206.3 dispersals) or
  Table 6. The July runs give 281.3 (9 areas) and 193.7 (7 areas). They used 200 maps, not
  the 100 stated in the Methods, and no stochastic mapping was run on the 554-tip tree.
- The time-stratified and root-constrained runs exist only for the July 555-tip inputs. The
  earlier period ends at 200 Ma, not the 100 Ma of the Methods; the tree root is 25.1 Ma, so
  the constraint covers 20-25 Ma.
- The script that drew the dispersal-summary figure (Fig. 7) was not found.
