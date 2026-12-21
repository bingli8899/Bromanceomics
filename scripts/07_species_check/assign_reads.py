#!/usr/bin/env python3
"""Assign each read to a taxon from BLAST tabular output (read on stdin).

Expected columns (-outfmt "6 qseqid sseqid pident length bitscore qlen"),
grouped by query as BLAST writes them.

For every read, keep only the subjects tied at the top bitscore, then take the
lowest common taxon of those subjects:
  one genus      -> assigned to that genus
  one subfamily  -> assigned to that subfamily
  otherwise      -> uninformative
Reads are also counted for a head-to-head pair of genera (--versus A B): a
read supports A when its top-tied subjects include A but not B, and vice versa.

For reads that hit both A and B, the best hit to each is also compared directly
(which genus scores higher, and at what identity). With --locus_sep, the part of
the subject id before the separator is taken as the locus, and the head-to-head
is also summarised per locus.
"""
import argparse
import collections
import statistics
import sys

p = argparse.ArgumentParser()
p.add_argument("--taxmap", required=True)
p.add_argument("--out_prefix", required=True)
p.add_argument("--min_len", type=int, default=100)
p.add_argument("--min_pident", type=float, default=90.0)
p.add_argument("--versus", nargs=2, default=["Puya", "Pitcairnia"])
p.add_argument("--locus_sep", default=None)
p.add_argument("--min_reads_per_locus", type=int, default=3)
args = p.parse_args()

tax = {}
for line in open(args.taxmap):
    f = line.rstrip("\n").split("\t")
    tax[f[0]] = (f[1], f[2], f[3])

A, B = args.versus
genus_n = collections.Counter()
subfam_n = collections.Counter()
versus_n = collections.Counter()
versus_label = collections.defaultdict(collections.Counter)
locus_side = collections.defaultdict(collections.Counter)
both = {"n": 0, A: 0, B: 0, "tie": 0}
both_idA, both_idB = [], []
n_reads = n_unin = 0
per_read = open(f"{args.out_prefix}.per_read.tsv", "w")
per_read.write("read\tbitscore\tpident\taln_len\tn_top_subjects\tlevel\ttaxon\ttop_genera\texample_subject"
               f"\tversus\tbest_pident_{A}\tbest_pident_{B}\tlocus\n")


def flush(q, hits):
    global n_reads, n_unin
    if not hits:
        return
    best = max(h[3] for h in hits)
    top = [h for h in hits if h[3] == best]
    genera = sorted({tax[h[0]][0] for h in top})
    subfams = sorted({tax[h[0]][1] for h in top})
    n_reads += 1
    if len(genera) == 1:
        level, taxon = "genus", genera[0]
        genus_n[taxon] += 1
        subfam_n[subfams[0]] += 1
    elif len(subfams) == 1 and subfams[0] != "NA":
        level, taxon = "subfamily", subfams[0]
        subfam_n[taxon] += 1
    else:
        level, taxon = "uninformative", "-"
        n_unin += 1
    ex = top[0]
    locus = ex[0].split(args.locus_sep)[0] if args.locus_sep else "-"
    side = "-"
    if (A in genera) != (B in genera):
        side = A if A in genera else B
        versus_n[side] += 1
        locus_side[locus][side] += 1
        for h in top:
            if tax[h[0]][0] == side:
                versus_label[side][tax[h[0]][2][:70]] += 1
                break
    # best hit to each of the two genera, wherever it ranks
    bA = max((h for h in hits if tax[h[0]][0] == A), key=lambda h: h[3], default=None)
    bB = max((h for h in hits if tax[h[0]][0] == B), key=lambda h: h[3], default=None)
    if bA and bB:
        both["n"] += 1
        both[A if bA[3] > bB[3] else B if bB[3] > bA[3] else "tie"] += 1
        both_idA.append(bA[1])
        both_idB.append(bB[1])
    per_read.write(f"{q}\t{best}\t{ex[1]}\t{ex[2]}\t{len(top)}\t{level}\t{taxon}\t{','.join(genera[:8])}\t{ex[0]}|{tax[ex[0]][2][:80]}"
                   f"\t{side}\t{bA[1] if bA else 'NA'}\t{bB[1] if bB else 'NA'}\t{locus}\n")


cur, hits = None, []
for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    q, s, pid, ln, bs = f[0], f[1], float(f[2]), int(f[3]), float(f[4])
    if q != cur:
        flush(cur, hits)
        cur, hits = q, []
    if ln >= args.min_len and pid >= args.min_pident and s in tax:
        hits.append((s, pid, ln, bs))
flush(cur, hits)
per_read.close()

with open(f"{args.out_prefix}.summary.txt", "w") as out:
    def w(s=""):
        out.write(s + "\n")
        print(s)

    w(f"reads with a qualifying hit: {n_reads}")
    w(f"  assigned to a single genus: {sum(genus_n.values())}")
    w(f"  assigned to a single subfamily (incl. genus-level): {sum(subfam_n.values())}")
    w(f"  uninformative (top hits span subfamilies): {n_unin}")
    w("\nGenus-level assignments (top 15):")
    for g, c in genus_n.most_common(15):
        w(f"  {g}\t{c}\t{100 * c / max(1, sum(genus_n.values())):.1f}%")
    w("\nSubfamily-level assignments:")
    for g, c in subfam_n.most_common():
        w(f"  {g}\t{c}\t{100 * c / max(1, sum(subfam_n.values())):.1f}%")
    w(f"\nHead to head, reads whose top hits include one genus but not the other:")
    for side in (A, B):
        w(f"  {side}\t{versus_n[side]}")
        for lab, c in versus_label[side].most_common(5):
            w(f"      {c}\t{lab}")
    if both["n"]:
        w(f"\nReads with a hit to both {A} and {B} (best hit to each compared): {both['n']}")
        w(f"  scores higher against {A}: {both[A]} ({100 * both[A] / both['n']:.1f}%)")
        w(f"  scores higher against {B}: {both[B]} ({100 * both[B] / both['n']:.1f}%)")
        w(f"  equal: {both['tie']} ({100 * both['tie'] / both['n']:.1f}%)")
        w(f"  mean identity to best {A} hit: {statistics.mean(both_idA):.2f}%   identical: {100 * sum(x == 100 for x in both_idA) / both['n']:.1f}%")
        w(f"  mean identity to best {B} hit: {statistics.mean(both_idB):.2f}%   identical: {100 * sum(x == 100 for x in both_idB) / both['n']:.1f}%")
    if args.locus_sep:
        k = args.min_reads_per_locus
        res = collections.Counter()
        for locus, c in locus_side.items():
            if c[A] + c[B] < k:
                continue
            res[A if c[A] > c[B] else B if c[B] > c[A] else "tie"] += 1
        w(f"\nPer locus (loci with >= {k} head-to-head reads): {sum(res.values())}")
        w(f"  majority of reads favour {A}: {res[A]}")
        w(f"  majority of reads favour {B}: {res[B]}")
        w(f"  tied: {res['tie']}")
