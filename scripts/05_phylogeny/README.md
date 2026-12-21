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
| `monophyly_test.R` | monophyletic, untested and para-/polyphyletic genera in the plastome ML tree, and the chi-squared test of Bromelioideae against the other subfamilies |

What is and is not established:

- No IQ-TREE `.iqtree`, `.log` or `.best_scheme.nex` file of the final plastome or nuclear
  runs, and no partition file or AMAS command, is kept locally (they are on the cluster).
- `build_partition.py` writes two partitions (exons, i.e. CDS/rRNA/tRNA, and spacers). The
  manuscript describes AMAS partitions with a model for every gene and spacer. Which scheme
  produced the partitioned tree of Fig. S2 has to be read from the cluster run.
- The nuclear ML tree was read from `partitions.nex.treefile`, so IQ-TREE was given a
  partition file; the AMAS call and `-m MFP+MERGE` in `nuclear_species_tree.sh` are a
  reconstruction consistent with that name.
- The original weighted-ASTRAL command, ASTER version and weighting mode were not found;
  only the input (`gene_tree_nuclear2hech.treefile`) and output names survive. The `wastral`
  line in `nuclear_species_tree.sh` uses the program defaults and is not a record of the run.
- No report of the partitioned-versus-unpartitioned comparison in Fig. S2 is kept locally,
  so neither its RF distance nor the "93.1%" in the legend can be checked here.
- Collapsing the 557-tip whole-plastome tree gives 123 genus-level tips. The saved
  `plastome_ml_genus.nwk` has 127 and matches the collapsed 583-tip plastid CDS tree
  in topology, support and branch lengths. Regenerate the genus tree from the intended
  species tree before plotting. The Table 1 test reads the full species tree directly.
- The mean ultrafast bootstrap of the final 557-tip ML tree is 91.0 +/- 16.3% over 554
  nodes; the manuscript's 91.3% matches earlier 583- and 586-tip versions of the tree.

`monophyly_test.R` finds the same counts as Table 1 (chi-squared = 2.01, P = 0.367) once
*Vriesea dubia*, *V. elata* and *V. zamorensis*, labelled *Vriesea* in the tree, are counted as
*Cipuropsis*, as in the manuscript. The original test was not saved as code.
