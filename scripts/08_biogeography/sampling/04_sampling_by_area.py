#!/usr/bin/env python3
"""Sampling fraction by biogeographic area: sampled plastome species vs. all Bromeliaceae species.
Run from the repository root (after scripts 01-03):
    python3 -I scripts/08_biogeography/sampling/04_sampling_by_area.py
Needs numpy, scipy, pillow. Reads existing repository files only; writes only to data/biogeography/sampling/.

INPUTS (read only)
  data/gbif/0036970-260226173443078.csv       GBIF download 10.15468/dl.7ff836 (genus, species, lat, lon)
  data/biogeography/biogeographic_areas_map.png          the authors' area map (manuscript Figure 3)
  data/biogeography/Brom_biogeo_557sp.csv                tips and hand-coded ranges (same as Brom_biogeobears.txt)
  data/biogeography/plastome_ranges_revised_554sp.csv    ranges after Tom's November 2026 review
  data/biogeography/sampling/coord_flags.tsv            from 03_flag_coordinates.R
  data/wcvp/wcvp_*_Bromeliaceae.csv   from 02_extract_wcvp_bromeliaceae.py

HOW A RECORD GETS AN AREA
  Exactly as in scripts/08_biogeography/ranges/screen_ranges_against_area_map.py (the map-reading code below is copied from that script,
  not imported, because importing it would re-run it and overwrite its outputs): the Figure 3 image is georeferenced
  (Mercator), each record takes the area whose colour lies under it or within 3 pixels (about 0.4 degree); Trinidad &
  Tobago is G; Juan Fernandez (K) is assigned by coordinates; records north of the map frame (33.4 N) are H.
  Records on no area ("none": Patagonia, Galapagos, Cocos, open sea) are not counted for any area.

HOW A SPECIES GETS AN AREA (GBIF)
  Localities = unique coordinates rounded to 0.01 degree. A species is counted as present in an area when
    PRIMARY rule : the area holds >= 5% of its localities (and >= 2 localities unless the species has < 5 in all),
                   OR the area holds >= 10 localities
    SHARE rule   : the 5% part only (first version of the rule; kept as a sensitivity check)
    ANY rule     : the area holds >= 1 locality (upper extreme; one stray record is enough)
  The ">= 10 localities" clause was added after comparing the SHARE rule with the authors' hand coding of the sampled
  species: for very widespread, heavily collected species (e.g. Tillandsia usneoides, 241 Caribbean localities = 2% of
  its total) the share alone dropped areas the authors had coded. Ten is the same threshold that
  scripts/08_biogeography/ranges/screen_ranges_against_area_map.py uses for a "cluster" of records that is not noise (CLUSTER_MIN).

SPECIES WITH NO USABLE GBIF RECORD
  Their areas come from the WCVP distribution (TDWG level-3 "botanical countries"). A botanical country that lies
  in one area gives that area with certainty. One that spans several areas (L3_AREAS below) gives each candidate
  area a probability = the share of species WITH records in that botanical country that are counted present in that
  area. This yields LOW (certain only), EXPECTED and HIGH (every candidate) totals.
"""
import os, csv, re, collections, json, math, sys
import numpy as np
from PIL import Image
from scipy import ndimage, stats

B = "data/biogeography/"
O = "data/biogeography/sampling/"
os.makedirs(O, exist_ok=True)
GBIF_RAW = "data/gbif/0036970-260226173443078.csv"
AREAS11 = "ABCDEFGHIJK"
NAMES = dict(A="Guayana Shield", B="Brazilian Shield", C="Amazonia", D="Andes", E="Mesoamerica", F="Caribbean",
             G="Northern South America", H="North America", I="Atacama Desert", J="Central coastal Chile",
             K="Juan Fernandez", IJK="Atacama + central coastal Chile + Juan Fernandez (nine-area I)")
SHARE, MINLOC, SMALL, ABSLOC = 0.05, 2, 5, 10   # presence rule
NPERM, SEED = 20000, 20261214
log = open(O + "step3_log.txt", "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")

# ------------------------------------------------------------------------------------------------------------
# ASSUMPTION TABLE: which of the authors' areas a TDWG level-3 botanical country can fall in.
# One letter = the whole unit lies in that area (certain). Several = the unit spans those areas (ambiguous).
# "" = outside all areas. Based on the Figure 3 boundaries (data/biogeography/biogeographic_area_boundaries.csv)
# and on Tom's decisions recorded in data/biogeography/correspondence_with_Tom.md.
# ------------------------------------------------------------------------------------------------------------
L3_AREAS = {
    # North America (H): every U.S. state
    **{c: "H" for c in "ALA ARI ARK FLA GEO LOU MRY MSI NCA NWM SCA TEX VRG".split()},
    # Mesoamerica (E): Mexico + Central America
    **{c: "E" for c in "MXC MXE MXG MXN MXS MXT MXI BLZ COS CPI ELS GUA HON NIC PAN".split()},
    # Caribbean (F): the islands. Trinidad-Tobago is G (Tom, 2026-11-18).
    **{c: "F" for c in "BAH CAY CUB DOM HAI JAM LEE PUE SWC TCI WIN".split()},
    "TRT": "G",
    "ARU": "FG", "NLA": "FG", "VNA": "FG",   # islands off Venezuela (Aruba, Curacao/Bonaire, Margarita ...): F or G
    "BER": "",                                # Bermuda: on no area
    # South America
    "BZE": "B", "BZL": "B", "BZS": "B", "PAR": "B", "URU": "B", "AGE": "B",
    "BZC": "BC",                              # Brazil West-Central: cerrado/Pantanal (B) and southern Amazonia (C)
    "BZN": "ABC",                             # Brazil North: Amazonia, Guayana Shield, and Tocantins cerrado (B)
    "AGW": "BD", "AGS": "D",
    "FRG": "ACG", "GUY": "ACG", "SUR": "ACG", # shield interior = A; coast = C as drawn, G per Tom's review
    "VEN": "ACDG", "CLM": "ACDG",
    "ECU": "CD", "PER": "CDI", "BOL": "BCD",
    "CLN": "DI", "CLC": "DIJ", "CLS": "DJ", "JNF": "K",
    "GAL": "", "GUI": "",                     # Galapagos; Guinea (Pitcairnia feliciana, West Africa)
}

# ---------------------------------------------- the area map (copied from scripts/08_biogeography/ranges/screen_ranges_against_area_map.py)
GEOREF = (7.0055676, 869.69082278, -6.93563409, 281.79726287)
COL = {"A": (75, 88, 158), "B": (140, 195, 229), "C": (178, 202, 98), "D": (177, 60, 113), "I": (189, 156, 114),
       "J": (117, 198, 119), "G": (71, 142, 134), "E": (242, 235, 97), "F": (220, 169, 74), "H": (225, 105, 92)}
MAPA = "ABCDEFGHIJ"
im = np.array(Image.open(B + "biogeographic_areas_map.png").convert("RGB")).astype(int)
Himg, Wimg, _ = im.shape
frame = np.zeros((Himg, Wimg), bool); frame[36:770, 52:824] = True
d = np.stack([np.sqrt(((im - np.array(COL[a])) ** 2).sum(2)) for a in MAPA])
lab = np.where(d.min(0) < 28, d.argmin(0), -1); lab[~frame] = -1
for i in range(len(MAPA)):
    cc, ncc = ndimage.label(lab == i)
    if ncc:
        sizes = ndimage.sum(lab == i, cc, range(1, ncc + 1))
        lab[np.isin(cc, [k + 1 for k, sz in enumerate(sizes) if sz < 60])] = -1
dist, idx = ndimage.distance_transform_edt(lab < 0, return_indices=True)
lab_fill = np.where((lab < 0) & (dist <= 3), lab[idx[0], idx[1]], lab)
def to_px(lon, lat):
    ax, bx, ay, by = GEOREF
    return ax * lon + bx, ay * np.degrees(np.log(np.tan(np.pi / 4 + np.radians(lat) / 2))) + by
TRIN = dict(lat0=9.95, lat1=11.45, lon0=-62.0, lon1=-60.4)
x0, y1 = to_px(TRIN["lon0"], TRIN["lat0"]); x1, y0 = to_px(TRIN["lon1"], TRIN["lat1"])
box = np.zeros_like(lab_fill, bool); box[int(np.floor(y0)):int(np.ceil(y1)) + 1, int(np.floor(x0)):int(np.ceil(x1)) + 1] = True
lab_fill[box & (lab_fill == MAPA.index("F"))] = MAPA.index("G")
dist_to = np.stack([ndimage.distance_transform_edt(lab_fill != i) for i in range(len(MAPA))])
def classify(lat, lon):
    if lon < -76 and -35 < lat < -32.5: return "K"
    x, y = to_px(lon, lat); xi, yi = int(round(x)), int(round(y))
    if yi < 36: return "H"
    xi = min(max(xi, 0), Wimg - 1); yi = min(max(yi, 0), Himg - 1)
    if TRIN["lat0"] < lat < TRIN["lat1"] and TRIN["lon0"] < lon < TRIN["lon1"]: return "G"
    dd = dist_to[:, yi, xi]; k = int(dd.argmin())
    return MAPA[k] if dd[k] <= 3 else "none"

# ---------------------------------------------- WCVP: accepted species, synonyms, native distribution
W = "data/wcvp/"
wn = list(csv.DictReader(open(W + "wcvp_names_Bromeliaceae.csv", encoding="utf-8"), delimiter="|", quoting=csv.QUOTE_NONE))
byid = {r["plant_name_id"]: r for r in wn}
def is_hybrid(r): return bool(r["species_hybrid"] or r["genus_hybrid"])
acc_sp = {r["taxon_name"]: r for r in wn if r["taxon_rank"] == "Species" and r["taxon_status"] == "Accepted" and not is_hybrid(r)}
n_acc_all = sum(r["taxon_rank"] == "Species" and r["taxon_status"] == "Accepted" for r in wn)
say("WCVP Bromeliaceae: accepted species %d, of which hybrids (named nothospecies) %d -> species used %d" %
    (n_acc_all, n_acc_all - len(acc_sp), len(acc_sp)))
name_rows = collections.defaultdict(list)
for r in wn:
    if r["taxon_rank"] in ("Species", "Variety", "Subspecies", "Form"): name_rows[r["taxon_name"]].append(r)
def to_species(r):
    """accepted, non-hybrid WCVP species name for a WCVP name row (infraspecific taxa collapse to their species)"""
    a = byid.get(r["accepted_plant_name_id"]) if r["accepted_plant_name_id"] else None
    if a is None: return None
    nm = (a["genus"] + " " + a["species"]).strip()
    return nm if nm in acc_sp else None
# Spelling variants. MANUAL: checked by eye against wcvp_names_Bromeliaceae.csv for the sampled tips.
MANUAL = {"Vriesea wawranea": "Vriesea wawrana", "Vriesea philippocoburgii": "Vriesea philippocoburgi", "Lutheria bibeatricis": "Lutheria bi-beatricis"}
def norm(n):                 # orthographic key: no hyphens, y = i, final -ii = -i
    g, _, e = n.partition(" "); e = e.replace("-", "").replace("y", "i")
    return g + " " + (e[:-1] if e.endswith("ii") else e)
norm_idx = collections.defaultdict(set)
for n_ in list(name_rows):
    if " " in n_ and n_.count(" ") == 1: norm_idx[norm(n_)].add(n_)
def reconcile(binomial):
    """-> (accepted species or None, how)"""
    rows = name_rows.get(binomial, [])
    if not rows:
        alt = {MANUAL[binomial]} if binomial in MANUAL else norm_idx.get(norm(binomial), set())
        if len(alt) == 1:
            a, how = reconcile(next(iter(alt)))
            return a, ("spelling variant, " + how) if a else how
        return None, "not in WCVP"
    if binomial in acc_sp: return binomial, "accepted"
    tg = {to_species(r) for r in rows if r["taxon_status"] == "Synonym"} - {None}
    if len(tg) == 1: return tg.pop(), "synonym"
    if len(tg) > 1: return None, "ambiguous synonym"
    return None, "in WCVP but not placed (unplaced/invalid/illegitimate/hybrid)"
native = collections.defaultdict(set); introduced = collections.defaultdict(set)
for r in csv.DictReader(open(W + "wcvp_distribution_Bromeliaceae.csv", encoding="utf-8"), delimiter="|", quoting=csv.QUOTE_NONE):
    nm = byid.get(r["plant_name_id"])
    if nm is None or not r["area_code_l3"]: continue
    sp = to_species(nm) if nm["taxon_status"] == "Accepted" else None     # infraspecific accepted taxa add to their species
    if sp is None: continue
    if r["introduced"] == "1": introduced[sp].add(r["area_code_l3"])
    elif r["location_doubtful"] == "0": native[sp].add(r["area_code_l3"])
unk = sorted({u for s_ in native.values() for u in s_} - set(L3_AREAS))
assert not unk, "level-3 codes missing from L3_AREAS: %s" % unk
say("WCVP species with at least one native level-3 unit: %d of %d" % (sum(bool(native[s_]) for s_ in acc_sp), len(acc_sp)))

# ---------------------------------------------- GBIF: clean step by step
flags = {}
for r in csv.DictReader(open(O + "coord_flags.tsv"), delimiter="\t"):
    flags[(float(r["lat"]), float(r["lon"]))] = (r["zero"] == "TRUE", r["centroid"] == "TRUE", r["inst"] == "TRUE", r["l3"] if r["l3"] not in ("", "NA") else None)
raw = []
for r in csv.DictReader(open(GBIF_RAW), delimiter="\t"):
    try: la, lo = float(r["decimallatitude"]), float(r["decimallongitude"])
    except ValueError: la = lo = float("nan")
    raw.append((r["species"], la, lo))
steps = []
def step(label, recs, note=""):
    steps.append([label, len(recs), len({r[0] for r in recs}), note]); say("  %-62s records %7d  species names %5d" % (label, len(recs), len({r[0] for r in recs})))
say("\nGBIF cleaning (download 0036970-260226173443078, doi 10.15468/dl.7ff836)")
step("0 as downloaded", raw, "already filtered at download: has coordinates, no geospatial issues, rank = species, present, not fossil/living specimen, >= 2 km from GBIF centroid, 48 country codes")
cur = [r for r in raw if r[0] and math.isfinite(r[1]) and math.isfinite(r[2])]; step("1 has a species name and coordinates", cur)
cur = [r for r in cur if not flags[(r[1], r[2])][0]]; step("2 drop zero or equal |lat|=|lon| coordinates", cur)
cur = [r for r in cur if not flags[(r[1], r[2])][1]]; step("3 drop country/province centroids (cc_cen, 1 km)", cur)
cur = [r for r in cur if not flags[(r[1], r[2])][2]]; step("4 drop records within 5 km of an institution (cc_inst)", cur)
cur = [r for r in cur if -125 < r[2] < -30 and -56 < r[1] < 50]; step("5 drop records outside the Americas box (lon -125..-30, lat -56..50)", cur)
cur = sorted(set(cur)); step("6 drop exact duplicates (same name and coordinates)", cur)
rec_map = {}; how_count = collections.Counter(); how_recs = collections.Counter(); unmatched = collections.Counter()
for n in {r[0] for r in cur}: rec_map[n] = reconcile(n)
for r in cur:
    how_count[rec_map[r[0]][1]] += 1
    if rec_map[r[0]][0] is None: unmatched[(r[0], rec_map[r[0]][1])] += 1
cur = [(rec_map[r[0]][0], r[1], r[2]) for r in cur if rec_map[r[0]][0]]
cur = sorted(set(cur)); step("7 names reconciled to WCVP accepted species (others dropped)", cur, "; ".join("%s: %d records" % kv for kv in how_count.most_common()))
say("     name outcomes (records):", dict(how_count))
say("     GBIF names: %d -> %s" % (len(rec_map), dict(collections.Counter(v[1] for v in rec_map.values()))))
with open(O + "gbif_names_not_reconciled.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["gbif_species_name", "reason", "n_records_after_step6"]); w.writerows([k[0], k[1], v] for k, v in unmatched.most_common())
before_native = cur
def in_native(r):
    u = flags[(r[1], r[2])][3]
    return u is not None and u in native[r[0]]
n_intro = sum(1 for r in cur if flags[(r[1], r[2])][3] in introduced[r[0]])
cur = [r for r in cur if in_native(r)]
step("8 keep records inside the species' WCVP native botanical countries", cur, "removes cultivated/introduced/misplaced records; %d of the removed records lie where WCVP lists the species as introduced" % n_intro)
cls_cache = {}
def cl(r):
    k = (r[1], r[2])
    if k not in cls_cache: cls_cache[k] = classify(*k)
    return cls_cache[k]
on_area = [r for r in cur if cl(r) != "none"]
step("9 records that fall on one of the 11 areas of the map", on_area, "the rest are on no coloured area")
with open(O + "gbif_cleaning_steps.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["step", "n_records", "n_species_names", "note"]); w.writerows(steps)

def localities(recs):
    """species -> area -> set of 0.01-degree localities; also species -> l3 -> area -> localities"""
    la = collections.defaultdict(lambda: collections.defaultdict(set)); lu = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(set)))
    for sp, lat, lon in recs:
        a = cl((sp, lat, lon))
        if a == "none": continue
        key = (round(lat, 2), round(lon, 2))
        la[sp][a].add(key); lu[sp][flags[(lat, lon)][3]][a].add(key)
    return la, lu
def presence(area_locs, rule):
    n = {a: len(v) for a, v in area_locs.items()}; tot = sum(n.values())
    if rule == "any": return {a for a in n if n[a] >= 1}
    sh = {a for a in n if n[a] / tot >= SHARE and (n[a] >= MINLOC or tot < SMALL)}
    return sh if rule == "share" else sh | {a for a in n if n[a] >= ABSLOC}

loc_nat, loc_nat_l3 = localities(cur)              # primary: with the WCVP native-country filter
loc_all, _ = localities(before_native)             # variant: without it

# ---------------------------------------------- sampled species
tips = [r for r in csv.DictReader(open(B + "Brom_biogeo_557sp.csv")) if not r["species_name"].startswith("Typha")]
mat = {l.split("\t")[0]: l.split("\t")[1].strip() for l in open(B + "Brom_biogeobears.txt").read().splitlines()[1:]}
assert len(tips) == 555 and all(mat[r["species_name"]] == r["range_ABCDEFGHIJK"] for r in tips), "Brom_biogeo_557sp.csv differs from Brom_biogeobears.txt"
revised = {r["original_tip"]: r["code_11areas"] for r in csv.DictReader(open(B + "plastome_ranges_revised_554sp.csv"))}
samp = []                                           # tip, binomial, accepted, how, coded letters, revised letters
for r in tips:
    t = r["species_name"]; bino = " ".join(re.sub(r"_(NC|SRR|ERR|BK|MZ|KR)\d+$", "", t).split("_")[:2])
    acc, how = reconcile(bino)
    coded = "".join(l for l, b in zip(AREAS11, r["range_ABCDEFGHIJK"]) if b == "1")
    rev = "".join(l for l, b in zip(AREAS11, revised[t]) if b == "1") if t in revised else "(removed)"
    samp.append([t, bino, acc, how, coded, rev])
hc = collections.Counter(s_[3] for s_ in samp)
say("\nSampled tips (555) reconciled to WCVP:", dict(hc))
S_acc = sorted({s_[2] for s_ in samp if s_[2]})
dup = [k for k, v in collections.Counter(s_[2] for s_ in samp if s_[2]).items() if v > 1]
say("distinct WCVP accepted species among the sampled tips: %d (tips sharing an accepted species: %s)" % (len(S_acc), "; ".join(dup) if dup else "none"))
with open(O + "sampled_tips_wcvp_names.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["tip", "binomial", "wcvp_accepted_species", "match", "coded_range_555", "revised_range_554"]); w.writerows(samp)
sampled_set = set(S_acc)

# ---------------------------------------------- per-species area sets
def fold(areas):            # add the combined nine-area area "IJK"
    return set(areas) | ({"IJK"} if set(areas) & set("IJK") else set())
COLS = list(AREAS11) + ["IJK"]
BLZ_ELS = {"BLZ", "ELS"}    # not requested in the GBIF download; both lie wholly in E
pres = {}; pres_any = {}; pres_share = {}; pres_nonat = {}; has_data = {}; n_blz = 0
for sp in acc_sp:
    if sp in loc_nat and loc_nat[sp]:
        p = presence(loc_nat[sp], "primary"); pa = presence(loc_nat[sp], "any"); ps = presence(loc_nat[sp], "share")
        if native[sp] & BLZ_ELS:
            n_blz += "E" not in p
            p.add("E"); pa.add("E"); ps.add("E")
        pres[sp], pres_any[sp], pres_share[sp], has_data[sp] = p, pa, ps, True
    else:
        has_data[sp] = False
    if sp in loc_all and loc_all[sp]: pres_nonat[sp] = presence(loc_all[sp], "primary")
say("\nSpecies with usable GBIF records (after step 9): %d of %d WCVP species; without: %d" % (sum(has_data.values()), len(acc_sp), len(acc_sp) - sum(has_data.values())))
say("  with records and native in Belize/El Salvador per WCVP but not placed in E by their GBIF records (E added from WCVP): %d" % n_blz)

# P(area | botanical country) from species with records
num = collections.defaultdict(collections.Counter); den = collections.Counter()
for sp in acc_sp:
    if not has_data[sp]: continue
    for u, d_ in loc_nat_l3[sp].items():
        den[u] += 1
        for a in d_:
            if a in pres[sp]: num[u][a] += 1
def p_area_given_l3(u):
    cand = L3_AREAS[u]
    if len(cand) <= 1: return {a: 1.0 for a in cand}
    if den[u] == 0: return {a: 1.0 / len(cand) for a in cand}
    return {a: num[u][a] / den[u] for a in cand}
with open(O + "p_area_given_botanical_country.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["tdwg_level3", "candidate_areas", "n_species_with_records_there"] + list(AREAS11))
    for u in sorted(L3_AREAS):
        pr = p_area_given_l3(u); w.writerow([u, L3_AREAS[u], den[u]] + [("%.3f" % pr[a]) if a in pr else "" for a in AREAS11])
prob = {}                    # species -> area -> probability of presence (1/0 for species with records)
low = {}; high = {}
for sp in acc_sp:
    if has_data[sp]:
        prob[sp] = {a: 1.0 for a in pres[sp]}; low[sp] = set(pres[sp]); high[sp] = set(pres[sp]); continue
    q = collections.defaultdict(lambda: 1.0); lo_, hi_ = set(), set()
    for u in native[sp]:
        cand = L3_AREAS[u]
        if len(cand) == 1: lo_.add(cand)
        hi_ |= set(cand)
        for a, p in p_area_given_l3(u).items(): q[a] *= (1 - p)
    prob[sp] = {a: 1 - v for a, v in q.items() if 1 - v > 0}; low[sp], high[sp] = lo_, hi_
def pr(sp, col):
    if col == "IJK": return 1 - np.prod([1 - prob[sp].get(a, 0.0) for a in "IJK"])
    return prob[sp].get(col, 0.0)

with open(O + "species_area_table.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["wcvp_species", "sampled", "source", "n_localities_on_map", "localities_per_area", "areas_primary_rule", "areas_any_rule",
                "areas_primary_rule_no_native_filter", "wcvp_native_level3", "areas_certain_from_wcvp", "areas_possible_from_wcvp"] + ["p_" + c for c in AREAS11])
    for sp in sorted(acc_sp):
        la = loc_nat.get(sp, {})
        w.writerow([sp, int(sp in sampled_set), "GBIF" if has_data[sp] else "WCVP only", sum(len(v) for v in la.values()),
                    " ".join("%s:%d" % (a, len(la[a])) for a in sorted(la)), "".join(sorted(pres.get(sp, ""))), "".join(sorted(pres_any.get(sp, ""))),
                    "".join(sorted(pres_nonat.get(sp, ""))), " ".join(sorted(native[sp])), "".join(sorted(low[sp])) if not has_data[sp] else "",
                    "".join(sorted(high[sp])) if not has_data[sp] else ""] + ["%.3f" % prob[sp].get(a, 0.0) for a in AREAS11])

# ---------------------------------------------- hand coding vs pipeline, sampled species only
say("\nSampled species: hand-coded areas vs areas given by this pipeline (species with GBIF records only)")
say("  area  hand  pipeline  both  hand_only  pipeline_only | share-rule  any-rule")
cmp_rows = []; tipsets = [(s_[2], fold(s_[4])) for s_ in samp if s_[2] and has_data[s_[2]]]
for c in COLS:
    hand = sum(c in h for _, h in tipsets); pipe = sum(c in fold(pres[a]) for a, _ in tipsets); both = sum(c in h and c in fold(pres[a]) for a, h in tipsets)
    anyr = sum(c in fold(pres_any[a]) for a, _ in tipsets); shr = sum(c in fold(pres_share[a]) for a, _ in tipsets)
    say("  %-4s %5d %8d %6d %9d %13d | %10d %9d" % (c, hand, pipe, both, hand - both, pipe - both, shr, anyr)); cmp_rows.append([c, NAMES[c], len(tipsets), hand, pipe, both, hand - both, pipe - both, shr, anyr])
exact = sum(h - {"IJK"} == pres[a] for a, h in tipsets); exact_s = sum(h - {"IJK"} == pres_share[a] for a, h in tipsets)
say("  identical area set under the share rule: %d; mean areas per species under the share rule %.2f" % (exact_s, np.mean([len(pres_share[a]) for a, _ in tipsets])))
say("  tips with GBIF records: %d | identical area set: %d (%.1f%%) | mean areas per species: hand %.2f, pipeline %.2f, any-record rule %.2f" %
    (len(tipsets), exact, 100.0 * exact / len(tipsets), np.mean([len(h - {"IJK"}) for _, h in tipsets]), np.mean([len(pres[a]) for a, _ in tipsets]), np.mean([len(pres_any[a]) for a, _ in tipsets])))
with open(O + "handcoded_vs_pipeline_sampled.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["area", "area_name", "n_tips_compared", "hand_coded", "pipeline_primary", "both", "hand_only", "pipeline_only", "pipeline_share_rule", "pipeline_any_rule"]); w.writerows(cmp_rows)

# ---------------------------------------------- totals, fractions, tests
def wilson(k, n, z=1.959964):
    if n == 0: return float("nan"), float("nan")
    p = k / n; den_ = 1 + z * z / n; c = (p + z * z / (2 * n)) / den_; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den_
    return c - h, c + h
allsp = sorted(acc_sp); P = np.array([[pr(sp, c) for c in COLS] for sp in allsp])       # species x area probabilities
is_s = np.array([sp in sampled_set for sp in allsp]); nS, nT = int(is_s.sum()), len(allsp)
tot_exp = P.sum(0); samp_exp = P[is_s].sum(0)
tot_low = np.array([sum(c in fold(low[sp]) for sp in allsp) for c in COLS]); tot_high = np.array([sum(c in fold(high[sp]) for sp in allsp) for c in COLS])
tot_gbif = np.array([sum(has_data[sp] and c in fold(pres[sp]) for sp in allsp) for c in COLS])
tot_any = np.array([sum(has_data[sp] and c in fold(pres_any[sp]) for sp in allsp) for c in COLS])
tot_nonat = np.array([sum(c in fold(pres_nonat.get(sp, ())) for sp in allsp) for c in COLS])
tot_share = np.array([sum(has_data[sp] and c in fold(pres_share[sp]) for sp in allsp) for c in COLS])
samp_share = np.array([sum(sp in sampled_set and has_data[sp] and c in fold(pres_share[sp]) for sp in allsp) for c in COLS])
samp_any = np.array([sum(sp in sampled_set and has_data[sp] and c in fold(pres_any[sp]) for sp in allsp) for c in COLS])
samp_nonat = np.array([sum(sp in sampled_set and c in fold(pres_nonat.get(sp, ())) for sp in allsp) for c in COLS])
samp_gbif = np.array([sum(sp in sampled_set and has_data[sp] and c in fold(pres[sp]) for sp in allsp) for c in COLS])
hand555 = np.array([sum(c in fold(s_[4]) for s_ in samp) for c in COLS])
hand554 = np.array([sum(c in fold(s_[5]) for s_ in samp if s_[5] != "(removed)") for c in COLS])
n554 = sum(s_[5] != "(removed)" for s_ in samp)
overall = nS / nT
say("\nFamily-wide: %d sampled WCVP species of %d (%.1f%%); 555 tips / %d = %.1f%%" % (nS, nT, 100 * overall, nT, 100 * 555 / nT))

rng = np.random.default_rng(SEED)
null = np.empty((NPERM, len(COLS)))
for i in range(NPERM):
    pick = rng.choice(nT, nS, replace=False)
    null[i] = (rng.random((nS, len(COLS))) < P[pick]).sum(0)
mu = null.mean(0)
p_perm = [(np.abs(null[:, j] - mu[j]) >= abs(samp_exp[j] - mu[j]) - 1e-9).mean() for j in range(len(COLS))]
j11 = [COLS.index(a) for a in "ABCDEFGH"] + [COLS.index("IJK")]                            # the nine areas
stat = lambda v: (((v[j11] - mu[j11]) ** 2) / mu[j11]).sum()
g_obs = stat(samp_exp); g_null = np.array([stat(null[i]) for i in range(NPERM)]); p_global = (g_null >= g_obs).mean()
say("Permutation test (%d draws of %d species from %d, seed %d): global statistic %.1f, null mean %.1f, null 95th pct %.1f, p = %.5f%s" %
    (NPERM, nS, nT, SEED, g_obs, g_null.mean(), np.percentile(g_null, 95), p_global, " (no draw as extreme)" if p_global == 0 else ""))
exp_h = hand555[j11].sum() * tot_exp[j11] / tot_exp[j11].sum()
chi = ((hand555[j11] - exp_h) ** 2 / exp_h).sum(); p_chi = stats.chi2.sf(chi, len(j11) - 1)
say("Chi-square, hand-coded 555 counts vs shares of the expected totals (9 areas): X2 = %.1f, df = %d, p = %.2e  [approximate: multi-area species counted in each area]" % (chi, len(j11) - 1, p_chi))

rows = []
say("\nPER AREA  (totals: WCVP species; expected = GBIF records + WCVP allocation for species without records)")
say("  area   total_low  total_exp  total_high | hand555  frac%   (95% CI)     ratio | like-for-like  frac%  ratio  perm_p")
for j, c in enumerate(COLS):
    f = hand555[j] / tot_exp[j]; lo_, hi_ = wilson(hand555[j], int(round(tot_exp[j]))) if hand555[j] <= round(tot_exp[j]) else (float("nan"), float("nan"))
    fl = samp_exp[j] / tot_exp[j]
    say("  %-4s %9d %10.1f %10d | %6d %7.1f (%4.1f-%4.1f) %7.2f | %12.1f %6.1f %6.2f %7.4f" %
        (c, tot_low[j], tot_exp[j], tot_high[j], hand555[j], 100 * f, 100 * lo_, 100 * hi_, f / (555 / nT), samp_exp[j], 100 * fl, fl / overall, p_perm[j]))
    rows.append([c, NAMES[c], tot_gbif[j], tot_low[j], round(tot_exp[j], 1), tot_high[j], tot_any[j], tot_nonat[j],
                 hand555[j], round(100 * f, 1), round(100 * lo_, 1), round(100 * hi_, 1), round(f / (555 / nT), 2),
                 round(100 * hand555[j] / tot_high[j], 1) if tot_high[j] else "", round(100 * hand555[j] / tot_low[j], 1) if tot_low[j] else "",
                 hand554[j], round(100 * hand554[j] / tot_exp[j], 1),
                 round(samp_exp[j], 1), round(100 * fl, 1), round(fl / overall, 2), round(float(mu[j]), 1), round(float(p_perm[j]), 4),
                 samp_gbif[j], round(100 * samp_gbif[j] / tot_gbif[j], 1) if tot_gbif[j] else "",
                 samp_any[j], round(100 * samp_any[j] / tot_any[j], 1) if tot_any[j] else "",
                 samp_nonat[j], round(100 * samp_nonat[j] / tot_nonat[j], 1) if tot_nonat[j] else "",
                 tot_share[j], samp_share[j], round(100 * samp_share[j] / tot_share[j], 1) if tot_share[j] else ""])
with open(O + "sampling_fraction_by_area.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["area", "area_name", "total_gbif_only", "total_low", "total_expected", "total_high", "total_gbif_any_record_rule", "total_gbif_no_native_filter",
                "sampled_hand_coded_555", "pct_sampled_hand_over_expected", "ci95_low", "ci95_high", "ratio_to_family_fraction_555",
                "pct_sampled_hand_over_total_high", "pct_sampled_hand_over_total_low",
                "sampled_hand_coded_revised_554", "pct_sampled_revised_over_expected",
                "sampled_like_for_like", "pct_like_for_like", "ratio_to_family_fraction_like_for_like", "expected_sampled_if_proportional", "permutation_p",
                "sampled_gbif_only", "pct_gbif_only", "sampled_any_rule", "pct_any_rule", "sampled_no_native_filter", "pct_no_native_filter",
                "total_gbif_share_rule", "sampled_share_rule", "pct_share_rule"])
    w.writerows(rows)

# ---------------------------------------------- (b) checklist only: WCVP by blocks and by botanical country
US = {c for c, a in L3_AREAS.items() if a == "H"}; MESO = {c for c, a in L3_AREAS.items() if a == "E"}; CARIB = {c for c, a in L3_AREAS.items() if a == "F"}
SA = {c for c, a in L3_AREAS.items() if a and c not in US | MESO | CARIB and c not in ("ARU", "NLA", "VNA")}
blocks = [("H North America (U.S. states)", US, "H"), ("E Mesoamerica (Mexico + Central America)", MESO, "E"),
          ("F Caribbean islands, excluding Trinidad-Tobago, Aruba, Neth. Antilles, Venezuelan Antilles", CARIB, "F"),
          ("F Caribbean islands, the same plus Aruba, Neth. Antilles, Venezuelan Antilles", CARIB | {"ARU", "NLA", "VNA"}, "F"),
          ("South America incl. Trinidad-Tobago (areas A B C D G I J K together)", SA, "ABCDGIJK"),
          ("K Juan Fernandez", {"JNF"}, "K"),
          ("Chile, all three botanical countries + Juan Fernandez", {"CLN", "CLC", "CLS", "JNF"}, None),
          ("Eastern/southern Brazil + Paraguay + Uruguay + NE Argentina (wholly in B)", {"BZE", "BZL", "BZS", "PAR", "URU", "AGE"}, None)]
say("\n(b) WCVP checklist only, blocks whose limits follow botanical countries")
brow = []
for name, units, letters in blocks:
    tot = sum(bool(native[sp] & units) for sp in allsp); sl = sum(bool(native[sp] & units) for sp in S_acc)
    hand = sum(bool(set(s_[4]) & set(letters)) for s_ in samp) if letters else ""
    lo_, hi_ = wilson(sl, tot)
    say("  %-88s total %5d | sampled (WCVP range) %4d = %5.1f%% (%4.1f-%4.1f) | hand-coded %s" % (name, tot, sl, 100 * sl / tot, 100 * lo_, 100 * hi_, hand))
    brow.append([name, " ".join(sorted(units)), tot, sl, round(100 * sl / tot, 1), round(100 * lo_, 1), round(100 * hi_, 1), hand, round(100 * hand / tot, 1) if letters else ""])
with open(O + "wcvp_blocks.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["block", "tdwg_level3_units", "wcvp_native_species", "sampled_species_native_there_per_wcvp", "pct", "ci95_low", "ci95_high",
                                    "sampled_tips_hand_coded_in_block_555", "pct_hand_coded"]); w.writerows(brow)
l3name = {}
for r in csv.DictReader(open(W + "wcvp_distribution_Bromeliaceae.csv", encoding="utf-8"), delimiter="|", quoting=csv.QUOTE_NONE): l3name[r["area_code_l3"]] = r["area"]
with open(O + "wcvp_by_botanical_country.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["tdwg_level3", "name", "candidate_areas", "wcvp_native_species", "sampled", "pct_sampled", "ci95_low", "ci95_high", "endemic_species", "endemic_sampled", "pct_endemic_sampled"])
    for u in sorted(L3_AREAS):
        tot = sum(u in native[sp] for sp in allsp); sl = sum(u in native[sp] for sp in S_acc)
        en = sum(native[sp] == {u} for sp in allsp); es = sum(native[sp] == {u} for sp in S_acc)
        if tot: lo_, hi_ = wilson(sl, tot); w.writerow([u, l3name.get(u, ""), L3_AREAS[u], tot, sl, round(100 * sl / tot, 1), round(100 * lo_, 1), round(100 * hi_, 1), en, es, round(100 * es / en, 1) if en else ""])
json.dump(dict(n_wcvp_species=nT, n_sampled_wcvp_species=nS, overall_fraction=overall, permutation=dict(n=NPERM, seed=SEED, global_stat=float(g_obs), p=float(p_global)),
               chi_square=dict(x2=float(chi), df=len(j11) - 1, p=float(p_chi)), rule=dict(share=SHARE, min_localities=MINLOC, small_total=SMALL, absolute_localities=ABSLOC)),
          open(O + "summary.json", "w"), indent=1)
log.close()
