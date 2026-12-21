# 4. Alignment

Needs MAFFT 7.526 and trimAl 1.5. The same two scripts are used for the plastomes
(one file) and the nuclear loci (one file per locus).

For the published alignment, use the accession map from the plastome folder on Figshare.
Nine taxa have different accessions in `data/accessions/plastome_accessions.tsv`. Using
that table on the saved 557-sequence alignment retains only 548 sequences.

```bash
bash scripts/04_alignment/align_mafft.sh unaligned aligned 16
bash scripts/04_alignment/trim_trimal.sh aligned trimmed

# plastome only
python scripts/04_alignment/filter_alignment.py -i trimmed/plastome_mafft_trimed.fasta -o plastome_filtered.fasta \
    --max_missing 0.5 --exclude reference_biased.txt
mkdir -p data/alignments
awk -F '\t' 'BEGIN {OFS="\t"; print "species","accession"} NR>1 {print $2,$1}' \
    data/figshare_upload/plastome/00_accession_to_taxon_557.tsv > data/alignments/plastome_ml.tsv
python scripts/04_alignment/subset_alignment.py -i plastome_filtered.fasta \
    -t data/alignments/plastome_ml.tsv -o data/alignments/plastome_557taxa
python scripts/04_alignment/alignment_stats.py data/alignments/plastome_557taxa.fasta
```

| File | Purpose |
|---|---|
| `align_mafft.sh` | `mafft --reorder --adjustdirectionaccurately` (the flags of the original script) |
| `trim_trimal.sh` | `trimal -automated1` |
| `filter_alignment.py` | drops sequences with more than 50% non-ACGT characters and listed accessions |
| `subset_alignment.py` | keeps one accession per species and renames sequences to species |
| `alignment_stats.py` | variable sites, GC content, missing data |

Plastome sequences were put in the same orientation by hand before alignment, and the
plastome alignment was checked in Geneious, where badly aligned ends were trimmed.
