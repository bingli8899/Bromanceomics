#!/usr/bin/env python3
"""
Collapse a species tree to genus and subfamily level.

Tips are renamed to their genus and every clade made of a single genus becomes one
tip, so a genus that shows up more than once in the output is not monophyletic.
The same is then done for subfamilies. Trees are rooted on Typha first.

python collapse_to_genus.py tree.treefile data/accessions/genus_to_subfamily.csv out_prefix
"""

import sys
import io
import copy
from collections import Counter
import pandas as pd
import dendropy
from Bio import Phylo

OUTGROUP = ["Typha_domingensis", "Typha_latifolia"]


def read_rooted(path):
    tree = dendropy.Tree.get(path=path, schema="newick", preserve_underscores=True)
    tree.is_rooted = True
    outgroup = [l.taxon for l in tree.leaf_node_iter() if l.taxon.label in OUTGROUP]
    mrca = tree.mrca(taxa=outgroup)
    if mrca.edge.tail_node is not None:
        tree.reroot_at_edge(mrca.edge, update_bipartitions=False)
    newick = tree.as_string(schema="newick").replace("[&R] ", "").replace("[&U] ", "")
    return Phylo.read(io.StringIO(newick.strip()), "newick")


def collapse(tree):
    """Merge every clade whose tips all carry the same name into one tip."""
    changed = True
    while changed:
        changed = False
        for clade in tree.find_clades(order="postorder"):
            if clade.is_terminal():
                continue
            names = {t.name for t in clade.get_terminals()}
            if len(names) == 1:
                clade.name = names.pop()
                clade.clades = []
                changed = True
                break


tree_file, subfamily_csv, prefix = sys.argv[1:4]
subfamily = dict(pd.read_csv(subfamily_csv).itertuples(index=False, name=None))

genus_tree = read_rooted(tree_file)
for tip in genus_tree.get_terminals():
    tip.name = tip.name.split("_")[0]
collapse(genus_tree)
Phylo.write(genus_tree, prefix + "_genus.nwk", "newick")

subfamily_tree = copy.deepcopy(genus_tree)
for tip in subfamily_tree.get_terminals():
    tip.name = subfamily.get(tip.name, "Unknown")
collapse(subfamily_tree)
Phylo.write(subfamily_tree, prefix + "_subfamily.nwk", "newick")

for level, tree in (("genera", genus_tree), ("subfamilies", subfamily_tree)):
    counts = Counter(t.name for t in tree.get_terminals())
    print(f"non-monophyletic {level}:", sorted(k for k, v in counts.items() if v > 1))
