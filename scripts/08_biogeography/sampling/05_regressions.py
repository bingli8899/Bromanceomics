#!/usr/bin/env python3
"""Is the sampled set representative of the family? Regress, across the nine areas used in
Appendix 6 (A-H, and Atacama + central coastal Chile + Juan Fernandez combined), each area's
share of the sampled species occurrences on its share of all bromeliad species occurrences.

Run from the repository root, after 04_sampling_by_area.py:
    python3 -I scripts/08_biogeography/sampling/05_regressions.py
Needs numpy and scipy.

Input : data/biogeography/sampling/sampling_fraction_by_area.csv
          total_expected                  species per area, all Bromeliaceae (GBIF + WCVP), rounded
                                          to whole species as in Appendix 6
          sampled_hand_coded_revised_554  sampled species per area after the range review
Output: data/biogeography/sampling/regressions.csv

x and y are each area's count divided by the column total (a species in several areas counts in
each). Linear: ordinary least squares of y on x. Power law: least squares of log10(y) on log10(x),
reported as y = a * x^b. P values are two-tailed t-tests of the slope (n - 2 = 7 d.f.).
"""
import csv
import numpy as np
from scipy import stats

IN = "data/biogeography/sampling/sampling_fraction_by_area.csv"
OUT = "data/biogeography/sampling/regressions.csv"
NINE = ["A", "B", "C", "D", "E", "F", "G", "H", "IJK"]

rows = {r["area"]: r for r in csv.DictReader(open(IN))}
total = np.array([round(float(rows[a]["total_expected"])) for a in NINE], float)
sampled = np.array([float(rows[a]["sampled_hand_coded_revised_554"]) for a in NINE])
x, y = total / total.sum(), sampled / sampled.sum()

lin = stats.linregress(x, y)
pw = stats.linregress(np.log10(x), np.log10(y))
out = [
    ["model", "equation", "slope", "intercept", "r2", "p_two_tailed", "df"],
    ["linear", "y = %.4f x + %.4f" % (lin.slope, lin.intercept), lin.slope, lin.intercept,
     lin.rvalue ** 2, lin.pvalue, len(x) - 2],
    ["power", "y = %.4f x^%.4f" % (10 ** pw.intercept, pw.slope), pw.slope, 10 ** pw.intercept,
     pw.rvalue ** 2, pw.pvalue, len(x) - 2],
]
with open(OUT, "w", newline="") as fh:
    csv.writer(fh).writerows(out)

print("area  all  sampled  share_all  share_sampled")
for a, t, s, px, py in zip(NINE, total, sampled, x, y):
    print("%-4s %5d %6d %9.3f %13.3f" % (a, t, s, px, py))
for r in out[1:]:
    print("%-6s %-24s r2 = %.4f  P = %.3g  (%d d.f.)" % (r[0], r[1], r[4], r[5], r[6]))
