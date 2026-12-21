#!/usr/bin/env python3
"""Build a BLAST reference from our nuclear loci (per-locus fasta files, unaligned).

Only loci that have at least one sequence from each of the two genera being compared are
kept, so a read can never be credited to one genus just because the other is missing at
that locus. Typha outgroups are dropped.

Output: <outdir>/own_nuclear_db.fasta and own_nuclear_db.taxmap.tsv
        (sseqid = <locus>__<taxon>; taxmap: sseqid, genus, subfamily, "<locus> <species>")
"""
import argparse
import csv
import glob
import os
import sys

from Bio import SeqIO

p = argparse.ArgumentParser()
p.add_argument("--loci_dir", required=True, help="folder with one fasta per locus")
p.add_argument("--names", required=True, help="csv with columns Name (sequence header) and species")
p.add_argument("--outdir", required=True)
p.add_argument("--versus", nargs=2, default=["Puya", "Pitcairnia"])
args = p.parse_args()

SUBFAM = {
    "Brocchinia": "Brocchinioideae", "Lindmania": "Lindmanioideae", "Navia": "Navioideae",
    "Hechtia": "Hechtioideae", "Puya": "Puyoideae",
    "Pitcairnia": "Pitcairnioideae", "Fosterella": "Pitcairnioideae", "Dyckia": "Pitcairnioideae",
    "Deuterocohnia": "Pitcairnioideae",
    "Ananas": "Bromelioideae", "Aechmea": "Bromelioideae", "Acanthostachys": "Bromelioideae",
    "Tillandsia": "Tillandsioideae", "Vriesea": "Tillandsioideae", "Guzmania": "Tillandsioideae",
    "Alcantarea": "Tillandsioideae", "Catopsis": "Tillandsioideae",
    "Glomeropitcairnia": "Tillandsioideae",
}
species = {}
with open(args.names, encoding="latin-1") as fh:
    for r in csv.DictReader(fh):
        sp = r["species"].strip().replace("_", " ").replace("�", "").replace("\xa0", "")
        sp = sp.replace("Pitcarnia", "Pitcairnia").replace("ramondii", "raimondii")
        species[r["Name"].strip()] = sp

A, B = args.versus
os.makedirs(args.outdir, exist_ok=True)
n_loci = n_kept = n_seq = 0
per_taxon = {}
with open(f"{args.outdir}/own_nuclear_db.fasta", "w") as fa, open(f"{args.outdir}/own_nuclear_db.taxmap.tsv", "w") as tm:
    for f in sorted(glob.glob(f"{args.loci_dir}/*.fasta")):
        locus = os.path.basename(f)[:-6]
        recs = [r for r in SeqIO.parse(f, "fasta") if not species.get(r.id, r.id).startswith("Typha")]
        genera = {species[r.id].split()[0] for r in recs}
        n_loci += 1
        if A not in genera or B not in genera:
            continue
        n_kept += 1
        for r in recs:
            sp = species[r.id]
            genus = sp.split()[0]
            seq = str(r.seq).replace("-", "")
            sid = f"{locus}__{r.id}"
            fa.write(f">{sid}\n{seq}\n")
            tm.write(f"{sid}\t{genus}\t{SUBFAM[genus]}\t{locus} {sp}\n")
            n_seq += 1
            per_taxon[sp] = per_taxon.get(sp, 0) + 1
print(f"loci kept: {n_kept} of {n_loci} (both {A} and {B} present); sequences: {n_seq}", file=sys.stderr)
for sp, c in sorted(per_taxon.items()):
    print(f"  {sp}\t{c}", file=sys.stderr)
