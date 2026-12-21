# 5. Phylogeny

Needs IQ-TREE 2.4.0, AMAS and ASTER (`wastral`).

```bash
# plastome
python scripts/05_phylogeny/build_partition.py --alignment data/alignments/plastome_557taxa_accessions.fasta \
    --ref_name NC080307 --genbank data/reference/NC_080307.1.gb \
    --ref_no_ir2 data/reference/NC080307.1_removed_IR2.fasta --out partitions_exon_spacer.txt
bash scripts/05_phylogeny/plastome_ml.sh data/alignments/plastome_557taxa.fasta partitions_exon_spacer.txt plastome_trees
python scripts/05_phylogeny/compare_trees.py plastome_trees/unpartitioned/unpart.treefile \
    plastome_trees/partitioned/exon_spacer.treefile
python scripts/05_phylogeny/collapse_to_genus.py plastome_trees/unpartitioned/unpart.treefile \
    data/accessions/genus_to_subfamily.csv data/trees/plastome_ml

# nuclear
bash scripts/05_phylogeny/gene_trees.sh trimmed_loci
bash scripts/05_phylogeny/nuclear_species_tree.sh trimmed_loci trimmed_loci/gene_trees.treefile nuclear_trees
```

| File | Purpose |
|---|---|
| `build_partition.py` | exon and spacer partitions from the NC_080307 annotation |
| `plastome_ml.sh` | unpartitioned and partitioned ML trees (ModelFinder, 1000 UFBoot, `-bnni`) |
| `compare_trees.py` | Robinson-Foulds agreement between two trees |
| `collapse_to_genus.py` | genus- and subfamily-level trees; lists non-monophyletic genera |
| `gene_trees.sh` | one ML tree per nuclear locus |
| `nuclear_species_tree.sh` | weighted ASTRAL tree, partitioned concatenated ML tree, gCF and sCF |

The archived IQ-TREE logs support the ML and concordance-factor settings. The
original weighted-ASTRAL invocation was not found; the `wastral` command in the
wrapper still needs confirmation. The plastome partition has two groups (exons
and spacers), rather than a separate group for every gene and spacer.
