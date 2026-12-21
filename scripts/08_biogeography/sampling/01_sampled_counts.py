#!/usr/bin/env python3
"""Step 1. Count sampled species per area from the BioGeoBEARS range matrices (read only).
Run from the repository root:  python3 -I scripts/08_biogeography/sampling/01_sampled_counts.py
Outputs: data/biogeography/sampling/step1_sampled_counts.csv and step1_log.txt
"""
import os, csv, sys
B = "data/biogeography/"; O = "data/biogeography/sampling/"
os.makedirs(O, exist_ok=True)
NAMES = dict(A="Guayana Shield", B="Brazilian Shield", C="Amazonia", D="Andes", E="Mesoamerica", F="Caribbean",
             G="Northern South America", H="North America", I="Atacama Desert", J="Central coastal Chile", K="Juan Fernandez")
EXPECTED = dict(A=42, B=218, C=44, D=180, E=190, F=33, G=54, H=13, I=10, J=7, K=1)   # counts reported for the original hand coding (555 tips)
log = open(O + "step1_log.txt", "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")

def read_matrix(path):
    with open(path) as fh:
        head = fh.readline().split("\t")
        ntax, nar = int(head[0]), int(head[1]); letters = head[2].strip().strip("()").split()
        rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    assert len(rows) == ntax, (len(rows), ntax); assert all(len(r[1]) == nar for r in rows)
    return letters, rows

out = []
for label, fn in [("original_555", "Brom_biogeobears.txt"), ("revised_554", "plastome_biogeobears_revised_554sp_10areas.txt")]:
    letters, rows = read_matrix(B + fn)
    brom = [r for r in rows if not r[0].startswith("Typha")]
    say("\n== %s  (%s)" % (label, B + fn))
    say("rows: %d | Typha rows: %d | bromeliad rows: %d | areas: %s" % (len(rows), len(rows) - len(brom), len(brom), "".join(letters)))
    cnt = {a: sum(r[1][i] == "1" for r in brom) for i, a in enumerate(letters)}
    nar = [r[1].count("1") for r in brom]
    single = sum(n == 1 for n in nar); zero = sum(n == 0 for n in nar)
    say("species in exactly one area: %d of %d (%.1f%%) | in no area: %d | sum of area counts: %d" %
        (single, len(brom), 100.0 * single / len(brom), zero, sum(cnt.values())))
    for a in letters:
        exp = EXPECTED.get(a) if label == "original_555" else ""
        say("  %s %-24s %4d %s" % (a, NAMES.get(a, "?"), cnt[a], ("(reported %d: %s)" % (exp, "MATCH" if exp == cnt[a] else "MISMATCH")) if exp != "" else ""))
        out.append([label, fn, a, NAMES.get(a, "?"), cnt[a], exp, len(brom)])
    if label == "original_555":
        ijk = sum(any(r[1][letters.index(x)] == "1" for x in "IJK") for r in brom)
        say("  I+J+K as one area (species in any of the three): %d (reported 18)" % ijk)
        ok = all(cnt[a] == EXPECTED[a] for a in EXPECTED) and len(brom) == 555 and single == 452 and ijk == 18
        say("STEP 1 RESULT:", "all counts match the reported counts" if ok else "MISMATCH - stop")
with open(O + "step1_sampled_counts.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["matrix", "file", "area", "area_name", "n_sampled_species", "reported_count", "n_bromeliad_species"]); w.writerows(out)
