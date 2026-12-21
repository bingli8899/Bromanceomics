# Compare the coded plastome ranges with GBIF records using OUR OWN area map (manuscript Figure 3).
# Run from the repository root:  python3 scripts/08_biogeography/ranges/screen_ranges_against_area_map.py   (needs pillow, numpy, scipy)
#
# The map image (data/biogeography/biogeographic_areas_map.png) is a Mercator map. Its georeference
# (pixels <-> longitude/latitude) was fitted by matching the image's land outline to Natural Earth
# coastlines; 97.3% of pixels agree. One pixel is about 1/7 degree (roughly 16 km).
# Each GBIF record is given the area whose colour lies under it. Because the areas are hand-drawn,
# a record counts as agreeing with a coded area if it lies within TOL pixels of that area.
#   Species with two or fewer records (MIN_RECORDS = 3) are not tested: so few records are unreliable.
#   OUTSIDE: >= 25% of a species' records (and >= 4, or all of them for a species with 3 records) lie on a mapped
#            area and farther than TOL from every coded area
#   CLUSTER: below that share, but >= 10 records lie outside, all in one uncoded area (a few stray records are
#            noise; ten or more in the same uncoded area are not)
#   EMPTY:   a coded area has no record within TOL of it (species with >= 20 records)
#
# ---------------------------------------------------------------------------------------------------
# AREA BOUNDARIES USED (read off the figure; approximate, good to about 1 degree)
# Degrees; south latitudes and west longitudes are negative. These are the outer limits of each
# coloured area. The areas are irregular shapes, not rectangles: the full outline, as west/east
# longitude limits for every 1-degree latitude band, is written to
# data/biogeography/biogeographic_area_boundaries.csv each time this script runs, and the same
# table of outer limits is printed. If the map image changes, update this comment from that output.
#
#   Area                        Latitude            Longitude          How it is drawn
#   A Guayana Shield            -1.3 to   8.3      -67.9 to -51.3     two joined lobes: S Venezuela, and the interior
#                                                                     of Guyana, Suriname, French Guiana and N Brazil
#   B Brazilian Shield         -38.2 to  -2.5      -67.3 to -34.8     E and central Brazil, Paraguay, Uruguay, the Chaco,
#                                                                     lowland SE Bolivia, N and central Argentina
#   C Amazonia                 -19.5 to   9.9      -76.9 to -40.6     Amazon basin, Orinoco lowlands, the coast of the
#                                                                     Guianas, N Brazilian coast, a tongue into central Brazil
#   D Andes                    -44.2 to  12.7      -81.5 to -61.2     a band 2-8 degrees wide from N Colombia/Venezuela to
#                                                                     S Chile/Argentina; includes the coast of Ecuador and N Peru
#   E Mesoamerica                7.0 to  32.6     -116.9 to -77.0     Mexico to Panama, up to the US-Mexico border
#   F Caribbean                  9.9 to  27.4      -85.0 to -59.9     Greater and Lesser Antilles, Bahamas
#                                                                     (the figure also colours Trinidad & Tobago as Caribbean; overridden, see G)
#   G Northern South America     8.3 to  11.9      -71.5 to -62.2     a coastal strip of Venezuela, PLUS Trinidad & Tobago, assigned by
#                                                                     coordinates (lat 9.95 to 11.45, lon -62.0 to -60.4). Tom decided on
#                                                                     2026-11-18 that Trinidad is Northern South America; the figure
#                                                                     will be corrected later.
#   H North America             25.0 to  33.7 *   -113.0 to -78.9     USA; * the map frame ends at 33.4 N, and every record
#                                                                     north of the frame is assigned to North America
#   I Atacama Desert           -32.2 to -13.9      -76.6 to -66.6     Pacific side from S Peru (about 14 S) to N-central Chile
#   J Central coastal Chile    -45.1 to -32.1      -74.9 to -70.2     Chile west of the Andes band
#   K Juan Fernandez           -35.0 to -32.5      west of -76.0      not a shape on the map: assigned by these coordinates
#
#   Map frame: latitude -57.4 to 33.4, longitude -116.7 to -6.5.
#   Tolerance: a record within TOL = 7 pixels (about 1 degree, 110 km) of a coded area counts as agreeing with it.
#   Records on no coloured area (Patagonia, ocean islands such as Cocos or Galapagos) are counted but not judged.
#   The 7-pixel tolerance is about 110 km at the equator and less at higher latitudes (about 95 km at 30 degrees),
#   because the map is Mercator. A record up to 3 pixels off a coloured area still takes that area's letter.
#   Records within INST_KM (5 km) of a botanical garden, zoo, herbarium, museum or university are dropped first
#   (institution list from the CoordinateCleaner R package, saved as data/biogeography/institutions_reference.csv).
# ---------------------------------------------------------------------------------------------------
import csv, re, collections
import numpy as np
from PIL import Image
from scipy import ndimage
B = "data/biogeography/"
GEOREF = (7.0055676, 869.69082278, -6.93563409, 281.79726287)   # ax, bx, ay, by (fitted; see header)
TOL = 7                                                          # pixels, about 1 degree / 110 km
MIN_RECORDS = 3                                                  # species with fewer records are not tested
CLUSTER_MIN = 10                                                 # records outside, in one uncoded area, that count as a cluster
INST_KM = 5.0                                                    # drop records within this distance of a botanical garden, zoo,
                                                                 # herbarium, museum or university (likely cultivated plants or
                                                                 # coordinates of the institution, not of the plant)
GBIF_RAW = "data/gbif/0036970-260226173443078.csv"
GBIF_USED = "data/gbif/gbif_records_used_after_institution_filter.tsv"   # written here, read by the R country script
COL = {"A": (75, 88, 158), "B": (140, 195, 229), "C": (178, 202, 98), "D": (177, 60, 113), "I": (189, 156, 114),
       "J": (117, 198, 119), "G": (71, 142, 134), "E": (242, 235, 97), "F": (220, 169, 74), "H": (225, 105, 92)}
AREAS = "ABCDEFGHIJ"
im = np.array(Image.open(B + "biogeographic_areas_map.png").convert("RGB")).astype(int)
Himg, Wimg, _ = im.shape
frame = np.zeros((Himg, Wimg), bool); frame[36:770, 52:824] = True
d = np.stack([np.sqrt(((im - np.array(COL[a])) ** 2).sum(2)) for a in AREAS])
lab = np.where(d.min(0) < 28, d.argmin(0), -1); lab[~frame] = -1
# drop specks: blended pixels along boundaries can mimic another area's colour
for i in range(len(AREAS)):
    cc, ncc = ndimage.label(lab == i)
    if ncc:
        sizes = ndimage.sum(lab == i, cc, range(1, ncc + 1))
        small = np.isin(cc, [k + 1 for k, sz in enumerate(sizes) if sz < 60])
        lab[small] = -1
# black lines (borders, rivers) inside a coloured area take the colour of the nearest coloured pixel within 3 px
dist, idx = ndimage.distance_transform_edt(lab < 0, return_indices=True)
near = lab[idx[0], idx[1]]
lab_fill = np.where((lab < 0) & (dist <= 3), near, lab)

def to_px(lon, lat):
    ax, bx, ay, by = GEOREF
    return ax * lon + bx, ay * np.degrees(np.log(np.tan(np.pi / 4 + np.radians(lat) / 2))) + by

# Trinidad & Tobago is Northern South America (Tom, 2026-11-18): recolour its pixels from Caribbean to G
# before distances are measured, so that Trinidad records are not also counted as "near the Caribbean".
TRIN = dict(lat0=9.95, lat1=11.45, lon0=-62.0, lon1=-60.4)
x0, y1 = to_px(TRIN["lon0"], TRIN["lat0"]); x1, y0 = to_px(TRIN["lon1"], TRIN["lat1"])
box = np.zeros_like(lab_fill, bool); box[int(np.floor(y0)):int(np.ceil(y1)) + 1, int(np.floor(x0)):int(np.ceil(x1)) + 1] = True
lab_fill[box & (lab_fill == AREAS.index("F"))] = AREAS.index("G")
dist_to = {a: ndimage.distance_transform_edt(lab_fill != i) for i, a in enumerate(AREAS)}

def to_lonlat(x, y):
    ax, bx, ay, by = GEOREF
    return (x - bx) / ax, np.degrees(2 * np.arctan(np.exp(np.radians((y - by) / ay))) - np.pi / 2)

# ---- write out the area boundaries as read from the figure, in longitude/latitude ----
# biogeographic_area_boundaries.csv: for every area and every 1-degree latitude band, the west and east
# longitude limits of the area in that band (several rows if the area is split in that band).
NAMES = {"A": "Guayana Shield", "B": "Brazilian Shield", "C": "Amazonia", "D": "Andes", "E": "Mesoamerica", "F": "Caribbean",
         "G": "Northern South America", "H": "North America", "I": "Atacama Desert", "J": "Central coastal Chile"}
brow = []; extent = {}
for i, a in enumerate(AREAS):
    yy, xx = np.nonzero(lab_fill == i)
    lon, lat = to_lonlat(xx, yy)
    extent[a] = (lat.min(), lat.max(), lon.min(), lon.max(), len(xx))
    band = np.floor(lat).astype(int)
    for b in sorted(set(band), reverse=True):
        xs_b = np.unique(xx[band == b])
        runs = np.split(xs_b, np.where(np.diff(xs_b) > 2)[0] + 1)          # gaps of > 2 px start a new segment
        for run in runs:
            if len(run) < 2: continue
            w, _ = to_lonlat(run.min(), 0); e, _ = to_lonlat(run.max(), 0)
            brow.append([a, NAMES[a], "%d to %d" % (b, b + 1), round(float(w), 1), round(float(e), 1)])
with open(B + "biogeographic_area_boundaries.csv", "w") as fh:
    wr = csv.writer(fh); wr.writerow(["area", "name", "latitude_band_deg", "west_limit_lon_deg", "east_limit_lon_deg"]); wr.writerows(brow)
print("Approximate extent of each area as drawn on the figure (degrees; S and W are negative):")
for a in AREAS:
    s_, n_, w_, e_, npx = extent[a]
    print("  %s %-24s lat %6.1f to %6.1f   lon %6.1f to %6.1f   (%d px)" % (a, NAMES[a], s_, n_, w_, e_, npx))
print("  K Juan Fernandez           assigned by coordinates: lat -35.0 to -32.5, lon west of -76.0")
print("  map frame: lat %.1f to %.1f, lon %.1f to %.1f; records north of the frame are assigned to North America" %
      (to_lonlat(0, 770)[1], to_lonlat(0, 36)[1], to_lonlat(52, 0)[0], to_lonlat(824, 0)[0]))

# ---- read GBIF records and drop those within INST_KM of an institution ----
from scipy.spatial import cKDTree
def unit(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.column_stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
inst = [(float(r["lat"]), float(r["lon"])) for r in csv.DictReader(open(B + "institutions_reference.csv"))]
tree = cKDTree(unit(np.array([i[0] for i in inst]), np.array([i[1] for i in inst])))
raw = [(r["genus"], r["species"], r["decimallatitude"], r["decimallongitude"])
       for r in csv.DictReader(open(GBIF_RAW), delimiter="\t")]
chord, _ = tree.query(unit(np.array([float(r[2]) for r in raw]), np.array([float(r[3]) for r in raw])))
km = 2 * 6371.0088 * np.arcsin(np.clip(chord / 2, 0, 1))
near_inst = km <= INST_KM
recs = collections.defaultdict(list); n_box = 0
with open(GBIF_USED, "w") as fh:
    fh.write("genus\tspecies\tdecimallatitude\tdecimallongitude\n")
    for (g, sp_, la_, lo_), drop in zip(raw, near_inst):
        if drop: continue
        fh.write("%s\t%s\t%s\t%s\n" % (g, sp_, la_, lo_))
        lat, lon = float(la_), float(lo_)
        if -125 < lon < -30 and -56 < lat < 50: recs[sp_].append((lat, lon)); n_box += 1
print("GBIF records: %d | within %.0f km of an institution, dropped: %d (%.1f%%) | used (inside the map box): %d" %
      (len(raw), INST_KM, near_inst.sum(), 100 * near_inst.mean(), n_box))

def classify(lat, lon):
    """area letter under the record, and distance (px) to every area"""
    if lon < -76 and -35 < lat < -32.5: return "K", {a: 999 for a in AREAS}
    x, y = to_px(lon, lat); xi, yi = int(round(x)), int(round(y))
    if yi < 36: return "H", {a: (0 if a == "H" else 999) for a in AREAS}          # north of the map frame: USA
    xi = min(max(xi, 0), Wimg - 1); yi = min(max(yi, 0), Himg - 1)
    dd = {a: dist_to[a][yi, xi] for a in AREAS}
    if TRIN["lat0"] < lat < TRIN["lat1"] and TRIN["lon0"] < lon < TRIN["lon1"]:    # Trinidad & Tobago = G
        dd["G"] = 0.0
        return "G", dd
    a = min(dd, key=dd.get)
    return (a if dd[a] <= 3 else "none"), dd

rows = [r for r in csv.DictReader(open(B + "Brom_biogeo_557sp.csv")) if not r["species_name"].startswith("Typha")]
out = []
for r in rows:
    spn = r["species_name"]
    coded = "".join(l for l, b in zip("ABCDEFGHIJK", r["range_ABCDEFGHIJK"]) if b == "1")
    bino = " ".join(re.sub(r"_(NC|SRR|ERR|BK|MZ|KR)\d+$", "", spn).split("_")[:2])
    pts = recs.get(bino, []); n = len(pts)
    if n == 0:
        out.append([spn, coded, n, "", "", "", "", "no GBIF name match", ""]); continue
    cls = [classify(*p) for p in pts]
    cnt = collections.Counter(c[0] for c in cls)
    outside = collections.Counter()
    for a, dd in cls:
        ok = (a in coded) or any(dd.get(c, 999) <= TOL for c in coded if c != "K")
        if not ok and a != "none": outside[a] += 1          # records on no mapped area (ocean islands, Patagonia) cannot be judged
    n_out = sum(outside.values()); flags = []
    if n < MIN_RECORDS:                                          # too few records to flag; placement is reported only
        out.append([spn, coded, n, " ".join("%s:%d" % kv for kv in cnt.most_common()), n_out, round(100 * n_out / n), "",
                    "2 or fewer records", " ".join("%s:%d" % kv for kv in outside.most_common())]); continue
    if n_out >= min(4, n) and n_out / n >= 0.25:
        flags.append("OUTSIDE %d%% (%s)" % (round(100 * n_out / n), ", ".join("%s %d" % kv for kv in outside.most_common(4))))
    else:
        for a_, v_ in outside.most_common():
            if v_ >= CLUSTER_MIN: flags.append("CLUSTER %s %d" % (a_, v_))
    if n >= 20:
        for c in coded:
            if c == "K": hit = cnt.get("K", 0) > 0
            else: hit = any(dd[c] <= TOL for a, dd in cls)
            if not hit: flags.append("EMPTY %s" % c)
    out.append([spn, coded, n, " ".join("%s:%d" % kv for kv in cnt.most_common()), n_out, round(100 * n_out / n),
                "; ".join(flags), "screened (sparse: 3-7 records)" if n < 8 else "screened",
                " ".join("%s:%d" % kv for kv in outside.most_common())])
w = csv.writer(open(B + "plastome_range_area_map_screen.csv", "w"))
w.writerow(["species", "coded", "n_records", "records_per_map_area", "n_outside_coded_areas", "pct_outside", "flags", "status", "outside_by_area"]); w.writerows(out)
fl = [o for o in out if o[6]]
print("species:", len(out), "| screened:", sum(o[7].startswith("screened") for o in out), "| flagged:", len(fl))
for o in sorted(fl, key=lambda o: (not o[6].startswith("OUTSIDE"), o[0])): print("%-38s %-9s n=%-6d %-44s %s" % (o[0], o[1], o[2], o[3][:44], o[6]))
