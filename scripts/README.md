# Scripts

Run examples from the repository root. Each folder describes its inputs and commands.
The biogeography preparation also needs the renamed tree written by step 9.
Some manuscript analyses are not included; see the biogeography README.
The monophyly chi-squared test and the regression and paired t-test of stem ages
also need separate scripts.

| Folder | Step |
|---|---|
| `01_download` | NCBI search, accession selection, read download and cleaning |
| `02_plastome_assembly` | plastome assembly, annotation, IR removal, CDS extraction |
| `03_nuclear_assembly` | HybPiper assembly of the Bromeliad1815 loci |
| `04_alignment` | MAFFT, trimAl, filtering to the final taxon set |
| `05_phylogeny` | plastome ML trees, nuclear gene trees, ASTRAL, concordance factors |
| `06_dating` | SortaDate locus selection and BEAST |
| `07_species_check` | BLAST check of the sample labelled *Pitcairnia punicea* |
| `08_biogeography` | BioGeoBEARS input and models |
| `09_figures` | tree figures and the species-richness map |
