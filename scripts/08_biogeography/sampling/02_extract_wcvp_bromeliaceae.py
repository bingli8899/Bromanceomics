#!/usr/bin/env python3
"""Extract Bromeliaceae from the WCVP zip (names + distribution) without unpacking the whole archive.
Run from the repository root:  python3 -I scripts/08_biogeography/sampling/02_extract_wcvp_bromeliaceae.py
Input : data/wcvp/wcvp.zip  (https://sftp.kew.org/pub/data-repositories/WCVP/wcvp.zip)
Output: data/wcvp/wcvp_names_Bromeliaceae.csv, wcvp_distribution_Bromeliaceae.csv
"""
import zipfile, io
D = "data/wcvp/"
z = zipfile.ZipFile(D + "wcvp.zip")
ids = set(); n = 0
with z.open("wcvp_names.csv") as fh, open(D + "wcvp_names_Bromeliaceae.csv", "w", encoding="utf-8") as out:
    f = io.TextIOWrapper(fh, encoding="utf-8", newline="")
    head = f.readline(); out.write(head); cols = head.rstrip("\n").split("|"); fam = cols.index("family")
    for line in f:
        p = line.split("|")
        if len(p) > fam and p[fam] == "Bromeliaceae":
            out.write(line); ids.add(p[0]); n += 1
print("WCVP name rows, Bromeliaceae:", n)
m = 0
with z.open("wcvp_distribution.csv") as fh, open(D + "wcvp_distribution_Bromeliaceae.csv", "w", encoding="utf-8") as out:
    f = io.TextIOWrapper(fh, encoding="utf-8", newline="")
    out.write(f.readline())
    for line in f:
        if line.split("|", 2)[1] in ids:
            out.write(line); m += 1
print("WCVP distribution rows, Bromeliaceae:", m)
for i in z.infolist(): print(i.filename, i.file_size, "%04d-%02d-%02d" % i.date_time[:3])
