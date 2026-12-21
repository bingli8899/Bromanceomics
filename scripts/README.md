# Scripts

Run examples from the repository root. Each folder describes its inputs and commands.

| Folder | Step |
|---|---|
| `01_download` | NCBI search, accession selection, read download and cleaning |
| `02_plastome_assembly` | plastome assembly, annotation, IR removal, CDS extraction |
| `03_nuclear_assembly` | HybPiper assembly of the Bromeliad1815 loci |
| `04_alignment` | MAFFT, trimAl, filtering to the final taxon set |
| `05_phylogeny` | plastome ML trees, nuclear gene trees, ASTRAL, concordance factors, genus monophyly test |
| `06_dating` | SortaDate locus selection, BEAST, node ages, plastome-nuclear age comparison |
| `07_species_check` | BLAST check of the sample labelled *Pitcairnia punicea* |
| `08_biogeography` | range coding, GBIF range check, regional representativeness, BioGeoBEARS and PhyBEARS runs |
| `09_figures` | tree figures and the species-richness map |

Dependencies between steps for the R scripts:

1. `09_figures/plot_plastome_chronogram.R` writes `data/trees/plastome_beast_mcc_renamed.nexus`,
   which `06_dating/summarize_node_ages.R` and `08_biogeography/prepare_biogeobears_input.R` read.
2. `08_biogeography/prepare_biogeobears_input.R`, then the range check, then
   `08_biogeography/ranges/build_revised_ranges.R` give the inputs of the biogeographic models.

Some manuscript analyses can be reproduced only in part from what is kept: see the notes at
the end of the `02`, `05`, `06` and `08` READMEs (coverage threshold, partition scheme,
weighted-ASTRAL command, plastome BEAST run, IR2 coordinates, stochastic-mapping totals).
