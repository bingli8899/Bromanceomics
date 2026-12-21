# Data

No sequence data are kept in this repository. Everything can be downloaded again from NCBI
with the accession tables below, and the final alignments are on figshare
(https://figshare.com/s/9b25dcbadef80b78d90f).

## Accession tables (`accessions/`)

| File | Content |
|---|---|
| `plastome_accessions.tsv` | The 557 taxa in the plastome dataset: species, accession, subfamily, and whether the plastome was taken from GenBank or assembled from WGS / target-capture reads. |
| `accession_to_species.tsv` | Every accession that was assembled or downloaded, including the ones dropped later (duplicates, unidentified species, hybrids, poor assemblies). |
| `nuclear_samples.csv` | The 28 samples in the nuclear dataset. Ten were assembled here from SRA reads; the others are from Li et al. (2026). |
| `genus_to_subfamily.csv` | Subfamily of each genus. |

## How the data were obtained

1. **Search.** GenBank and SRA were searched for Bromeliaceae with EDirect
   (`scripts/01_download/metadata_download.sh`, run on 5 Feb 2025):
   complete plastomes (title contains plastome / plastid genome / chloroplast),
   WGS and genome-skimming runs, and target-capture runs.
2. **One accession per species.** A GenBank plastome was used when a species had one. Otherwise
   we took a WGS run, and a target-capture run only if there was no WGS run. When a species had
   several runs, the one with the most bases was kept.
3. **Download.** Plastome records with `efetch`, reads with `fasterq-dump`.
4. **Outgroups.** *Typha latifolia* (SRR15691252) and *T. domingensis* (SRR15680749).
5. **References.** *Puya raimondii* NC_062148.1 (mapping reference) and *Pitcairnia breedlovei*
   NC_080307.1 (annotation used for the exon/spacer partition), both from GenBank.
6. **Nuclear targets.** The Bromeliad1815 target file and the assembled loci of 18 samples are
   from Li et al. (2026).
7. **Occurrences.** GBIF occurrence download for Bromeliaceae, GBIF.org (14 March 2026),
   https://doi.org/10.15468/dl.7ff836 (key 0036970-260226173443078; 489,182 records with
   coordinates and no geospatial issues, fossil and living specimens excluded), used for the
   species-richness map, the range check and the sampling analysis.
8. **Checklist.** World Checklist of Vascular Plants (`wcvp.zip`, files dated 4 June 2026,
   https://sftp.kew.org/pub/data-repositories/WCVP/) and the TDWG level-3 botanical
   countries (`level3.geojson`, https://github.com/tdwg/wgsrpd).

## Local layout

The scripts expect these folders under `data/` (all ignored by git):

```
data/
  ncbi_metadata/    search results and download lists written by GetData.py
  reference/        NC_062148.1 and NC_080307.1 (fasta + GenBank)
  alignments/       final plastome and nuclear alignments
  trees/            ML, ASTRAL and BEAST trees, under the names used in the scripts
  biogeography/     range coding (Appendix 5), range-check inputs and outputs, model inputs
    sampling/       outputs of the sampling-by-area analysis (Appendix 6)
    runs_2026-07/   tree and range files of the July 2026 model runs
  gbif/             GBIF download, its query (filter.json) and download metadata
  wcvp/             WCVP download and its Bromeliaceae extracts
  tdwg/             TDWG level-3 polygons
  figshare_upload/  the files deposited on figshare
```

Trees used by the R scripts (`data/trees/`):

| File | Content |
|---|---|
| `plastome_beast_mcc.tre` | plastome BEAST MCC tree, birth-death prior, 586 tips, with HPD intervals |
| `plastome_ml_unpartitioned.treefile` | plastome ML tree, 557 tips, ultrafast bootstrap |
| `plastome_ml_genus.nwk`, `plastome_ml_subfamily.nwk` | the same collapsed to genera and subfamilies |
| `nuclear_beast_mcc.tree` | nuclear BEAST MCC tree, birth-death prior, 28 tips |
| `nuclear_ml_gcf_scf.tree` | nuclear partitioned ML tree with bootstrap, gCF and sCF |
| `nuclear_wastral.tre` | nuclear weighted-ASTRAL tree, rooted |
