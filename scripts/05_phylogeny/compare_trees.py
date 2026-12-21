#!/usr/bin/env python3
"""
Robinson-Foulds distance between two trees on their shared taxa, reported as the
share of bipartitions in agreement.

python compare_trees.py unpart.treefile exon_spacer.treefile
"""

import sys
import dendropy
from dendropy.calculate import treecompare

tns = dendropy.TaxonNamespace()
a, b = [dendropy.Tree.get(path=p, schema="newick", taxon_namespace=tns, preserve_underscores=True)
        for p in sys.argv[1:3]]

shared = {l.taxon.label for l in a.leaf_node_iter()} & {l.taxon.label for l in b.leaf_node_iter()}
for tree in (a, b):
    tree.retain_taxa_with_labels(shared)
    tree.encode_bipartitions()

rf = treecompare.symmetric_difference(a, b)
max_rf = 2 * (len(shared) - 3)   # unrooted binary trees
print(f"shared taxa: {len(shared)}")
print(f"RF = {rf} (max {max_rf}), agreement = {100 * (1 - rf / max_rf):.1f}%")
