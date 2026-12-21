# Bromeliaceae plastid and nuclear phylogenomics

Code for "Plastid and nuclear phylogenomics and historical biogeography of Bromeliaceae (Poales)"
(Li, Landis, Matzke & Givnish).

We assembled plastomes for 555 bromeliad species (plus two *Typha* outgroups) and 1815 nuclear
loci for 26 species from public GenBank and SRA data, built ML, coalescent and dated trees, and
used the dated plastome tree for biogeographic analyses.

## Layout

| Folder | What is in it |
|---|---|
| [data/](data/) | How the data were obtained, and the accession tables. Sequence data are not stored here. |
| [scripts/](scripts/) | The pipeline, one numbered folder per step. |

## Pipeline

| Step | Folder | Tools |
|---|---|---|
| 1. Search NCBI, pick one accession per species, download and clean reads | [01_download](scripts/01_download/) | EDirect 22.4, SRA Toolkit 3.2.1, fastp 0.24.0 |
| 2. Reference-based plastome assembly, annotation, IR removal | [02_plastome_assembly](scripts/02_plastome_assembly/) | BWA-MEM 0.7.19, SAMtools/BCFtools 1.21, plann 1.1.2 |
| 3. Nuclear locus assembly | [03_nuclear_assembly](scripts/03_nuclear_assembly/) | HybPiper 2.3.2 |
| 4. Alignment, trimming, filtering | [04_alignment](scripts/04_alignment/) | MAFFT 7.526, trimAl 1.5 |
| 5. ML trees, species tree, concordance factors, genus monophyly | [05_phylogeny](scripts/05_phylogeny/) | IQ-TREE 2.4.0, AMAS, weighted ASTRAL, R |
| 6. Divergence times and plastome-nuclear age comparison | [06_dating](scripts/06_dating/) | SortaDate, BEAST 2.7.7, R |
| 7. Identity check of the "*Pitcairnia punicea*" sample | [07_species_check](scripts/07_species_check/) | BLAST+ |
| 8. Range coding and GBIF check, sampling by area, ancestral ranges | [08_biogeography](scripts/08_biogeography/) | GBIF, WCVP, CoordinateCleaner, BioGeoBEARS, PhyBEARS.jl |
| 9. Figures | [09_figures](scripts/09_figures/) | R (ape, ggtree, phytools) |

Python scripts need `pandas`, `numpy`, `scipy`, `pillow`, `biopython` and `dendropy`
(`openpyxl` for the range-review workbook). Shell and Python scripts take
their inputs as arguments; R scripts are run from the repository root and read from `data/`.

## Data

Raw reads and plastome records are public (accessions in [data/accessions/](data/accessions/)).
The final alignments are on figshare: https://figshare.com/s/9b25dcbadef80b78d90f
