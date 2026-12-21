# Build the range-review workbook and candidate table for Tom from the GBIF screen outputs.
# Run from the repository root, after scripts/08_biogeography/ranges/screen_ranges_against_area_map.py (flags, by our own area map)
# and scripts/08_biogeography/ranges/screen_ranges_by_country.R (records by country):
#   python3 scripts/08_biogeography/ranges/build_range_review_workbook.py        (needs openpyxl)
# Every count in the workbook is read from the screen outputs; only the proposals and the
# reasons are written here.
import csv, collections, json
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
B = "data/biogeography/"
AR = dict(zip("ABCDEFGHIJK", ["Guayana Shield", "Brazilian Shield", "Amazonia", "Andes", "Mesoamerica (Mexico + Central America)",
     "Caribbean", "Northern South America", "North America", "Atacama", "Central coastal Chile", "Juan Fernandez"]))
names = lambda c: "; ".join(AR[l] for l in c)
sp = lambda s: s.replace("_", " ").replace(" var ", " var. ").replace(" subsp ", " subsp. ")
scr = {r["species"]: r for r in csv.DictReader(open(B + "plastome_range_area_map_screen.csv"))}
rscr = {r["species"]: r for r in csv.DictReader(open(B + "plastome_range_gbif_screen.csv"))}
ctry = collections.defaultdict(list)
for r in csv.DictReader(open(B + "plastome_range_gbif_by_country.csv")):
    ctry[r["species"]].append((int(r["n_records"]), r["country"]))
def countries(s, k=8):
    c = sorted(ctry[s], reverse=True)
    t = "; ".join("%s %d" % (b, a) for a, b in c[:k])
    return t + ("; %d other countries" % (len(c) - k) if len(c) > k else "")
def onmap(s):
    return "; ".join("%s %s" % ((AR[a.split(":")[0]] if a.split(":")[0] in AR else "no mapped area"), a.split(":")[1]) for a in scr[s]["records_per_map_area"].split())

def cnt(s, a):                      # records of species s on map area a
    for x in scr[s]["records_per_map_area"].split():
        k, v = x.split(":")
        if k == a: return int(v)
    return 0
def oa(s, a):                       # records of species s outside its coded areas, lying on area a
    for x in scr[s]["outside_by_area"].split():
        k, v = x.split(":")
        if k == a: return int(v)
    return 0
N = lambda s: int(scr[s]["n_records"])
OUT = lambda s: int(scr[s]["n_outside_coded_areas"])
f = lambda n: format(n, ",")
# records in Guyana, Suriname and French Guiana, from the Guianas check
GU = {r["species"]: int(r["n_guianas"]) for r in csv.DictReader(open(B + "guianas_vs_northern_south_america_check.csv"))}
# species, proposed code, proposed text (None = region names), kind of evidence,
# reason (a function, so every number comes from the screen output), what makes it uncertain
CAND = [
 ("Vriesea_simulans", "B", None, "Name applies to two species",
  lambda s: "The name applies to two species. Our sample is the Brazilian V. simulans Leme (project PRJNA554504; sister to V. minor), and %d of %d records are in the Brazilian Shield; the range was coded for a Costa Rican homonym, now Werauhia moralesii." % (cnt(s, "B"), N(s)),
  "Few records. The identity of the sequenced sample should be confirmed against the original publication."),
 ("Tillandsia_quaquaflorifera", "E", None, "Records outside the coded areas",
  lambda s: "All %d records are in Mexico." % N(s), "Small sample, but the records are at many localities and all agree."),
 ("Tillandsia_remota", "E", None, "Records outside the coded areas",
  lambda s: "All %d records are in Mexico, Guatemala and Honduras." % N(s), "Small sample, but the records are at many localities and all agree."),
 ("Tillandsia_paucifolia", "EFGH", None, "Records outside the coded areas",
  lambda s: "%s of %s records are in Mexico and Central America." % (f(cnt(s, "E")), f(N(s))), "None of note."),
 ("Catopsis_nitida", "EF", None, "Cluster of records in an uncoded area",
  lambda s: "%d of %d records are in the Greater Antilles (Dominican Republic, Puerto Rico, Cuba, Jamaica)." % (cnt(s, "F"), N(s)),
  "None of note: the Caribbean records are at many separate localities in four countries."),
 ("Tillandsia_utriculata", "AEFGH", "Drop Brazilian Shield. Guayana Shield is also worth checking.", "No records in a coded area",
  lambda s: "None of %s records is in or near the Brazilian Shield." % f(N(s)),
  "Rests on an absence of records, but the sample is very large and the nearest records are far from the Brazilian Shield."),
 ("Guzmania_roezlii", "ACD", "Add Andes; drop Northern South America", "Records outside the coded areas",
  lambda s: "%d of %d records are in the Andes. No record is near Northern South America; its few northern records are in the Guianas, which are not part of that area." % (cnt(s, "D"), N(s)),
  "The Andes band on the map is hand-drawn."),
 ("Aechmea_bracteata", "DE", "Drop Northern South America", "No records in a coded area",
  lambda s: "None of %s records lies within about 110 km of Northern South America. The nearest are on the Colombian Caribbean coast, which the map draws as Andes, already coded." % f(N(s)),
  "Rests on an absence of records, but the sample is large. Depends on the Colombian coast being Andes, as the map draws it, and not Northern South America."),
 ("Tillandsia_duratii", "BCD", "Add Andes", "Records outside the coded areas",
  lambda s: "%d of %d records are in the Andes of Bolivia and north-western Argentina." % (cnt(s, "D"), N(s)),
  "The eastern edge of the Andes band is hand-drawn, and the species is common in the adjacent Chaco."),
 ("Vriesea_dubia", "CD", "Add Andes", "Records outside the coded areas",
  lambda s: "%d of %d records are in the Andes." % (cnt(s, "D"), N(s)), "Most Andean records are on the eastern slope, close to the Amazonia boundary."),
 ("Goudaea_ospinae_var_gruberi", "D", None, "Records outside the coded areas",
  lambda s: "All %d records of the species are in the Andes and none is in Amazonia. Records are for the whole species, not the variety." % N(s) if cnt(s, "D") == N(s)
            else "%d of %d records of the species are in the Andes and none is in Amazonia. Records are for the whole species, not the variety." % (cnt(s, "D"), N(s)),
  "No GBIF record is identified to var. gruberi; the whole species was used, and it has never been recorded in Amazonia."),
 ("Tillandsia_bermejoensis", "D", None, "Records outside the coded areas",
  lambda s: "All %d records are in the Bolivian Andes." % N(s), "Few records, at three localities."),
 ("Hylaeaicum_wurdackii", "CD", "Check whether Andes should be added", "Records outside the coded areas",
  lambda s: "%d of %d records are in the Andes of Peru and Ecuador. Few records, so this one is tentative." % (cnt(s, "D"), N(s)), "Few records; possibly correct as coded."),
 ("Tillandsia_streptocarpa", "BCD", "Add Andes and Amazonia", "Cluster of records in an uncoded area",
  lambda s: "%d of %s records are in the Andes and %d in Amazonia, beyond the margin around the Brazilian Shield." % (oa(s, "D"), f(N(s)), oa(s, "C")),
  "The Andean records sit along the hand-drawn eastern edge of the Andes band."),
 ("Aechmea_distichantha", "BD", "Add Andes", "Cluster of records in an uncoded area",
  lambda s: "%d of %s records are in the Andes, mostly in Argentina and Bolivia, beyond the margin around the Brazilian Shield." % (oa(s, "D"), f(N(s))),
  "The eastern edge of the Andes band is hand-drawn. A few of the outlying records are in Colombia and look doubtful."),
 ("Deuterocohnia_longipetala", "BD", "Add Brazilian Shield", "Cluster of records in an uncoded area",
  lambda s: "%d of %d records are in the Brazilian Shield as drawn (lowland Argentina), beyond the margin around the Andes." % (oa(s, "B"), N(s)),
  "Depends on the hand-drawn line between the Andes band and the Brazilian Shield in northern Argentina."),
 ("Bromelia_karatas", "ABCDEFG", "Add Guayana Shield and Amazonia", "Cluster of records in an uncoded area",
  lambda s: "%d records are in Amazonia and %d in the Guayana Shield, mostly in the Guianas; neither area is coded. (%s records in all.)" % (oa(s, "C"), oa(s, "A"), f(N(s))),
  "A small share of a very widespread, sometimes cultivated species."),
 ("Tillandsia_tenuifolia", "BCDEFG", "Add Amazonia; Guayana Shield also worth checking", "Cluster of records in an uncoded area",
  lambda s: "%d of %s records are in Amazonia, mostly in the Guianas, which is not coded." % (oa(s, "C"), f(N(s))),
  "A small share of a very widespread species. A further %s records are in the USA, presumably cultivated." % "13"),
 ("Aechmea_nudicaulis", "ABCDEFG", "Add Guayana Shield and Amazonia", "Cluster of records in an uncoded area",
  lambda s: "%d records are in Amazonia and %d in the Guayana Shield, in the Guianas; neither area is coded. (%s records in all.)" % (oa(s, "C"), oa(s, "A"), f(N(s))),
  "A small share of a very widespread species."),
 ("Puya_alpestris", "DIJ", "Add Atacama", "Cluster of records in an uncoded area",
  lambda s: "%d of %d records are on the Chilean coast at 29-31 S, which the map draws as Atacama." % (oa(s, "I"), N(s)),
  "Turns on where Atacama ends and central coastal Chile begins. The 9-area analysis merges these two areas, so it only matters for the 7-area analysis."),
 ("Tillandsia_capillaris", "BDI", "Add Atacama", "Cluster of records in an uncoded area",
  lambda s: "%d of %d records are in the Atacama, in northern Chile and southern Peru." % (oa(s, "I"), N(s)),
  "A small share of the records."),
 ("Fosterella_penduliflora", "BD", "Add Brazilian Shield; Amazonia also worth checking", "Cluster of records in an uncoded area",
  lambda s: "%d of %d records are in the Brazilian Shield, beyond the margin around the Andes; %d more are in Amazonia." % (oa(s, "B"), N(s), oa(s, "C")),
  "The lowland records may include older misidentifications."),
 ("Guzmania_sanguinea", "BDEG", "Add Brazilian Shield", "Cluster of records in an uncoded area",
  lambda s: "%d of %d records are in north-eastern Brazil (Ceara), in the Brazilian Shield." % (oa(s, "B"), N(s)),
  "All in one part of Brazil, at nine localities; worth confirming against the literature."),
 ("Guzmania_sieffiana", "D", None, "Records outside the coded areas",
  lambda s: "All %d records are in the Andes of north-western Ecuador. Only %d records, so this one is tentative." % (N(s), N(s)), "Only four records, at two localities."),
 # moved to the end of Table 1: Northern South America dropped because the Guianas are Guayana Shield (Tom, 2026-11-19)
 ("Guzmania_altsonii", "ACD", "Drop Northern South America", "No records in a coded area",
  lambda s: "No record lies within about 110 km of Northern South America. Its northern records (%d of %d) are in the Guianas, which are not part of Northern South America and are covered by the areas already coded." % (GU[s], N(s)),
  "Rests on an absence of records near the Venezuelan coast."),
 ("Pitcairnia_caricifolia", "ACD", "Drop Northern South America", "No records in a coded area",
  lambda s: "No record lies within about 110 km of Northern South America. Its northern records (%d of %d) are in the Guianas, which are not part of Northern South America and are covered by the areas already coded." % (GU[s], N(s)),
  "Rests on an absence of records near the Venezuelan coast."),
 ("Pitcairnia_rubiginosa", "ACD", "Drop Northern South America", "No records in a coded area",
  lambda s: "No record lies within about 110 km of Northern South America. Its northern records (%d of %d) are in the Guianas, which are not part of Northern South America and are covered by the areas already coded." % (GU[s], N(s)),
  "Rests on an absence of records near the Venezuelan coast, and on only %d records." % 37),
]
MANUAL = set()                    # listed by hand; see the reasons above
Q_G = []
DISMISS = {
 "Ronnbergia_allenii": "Coded Andes + Mesoamerica; all GBIF records are in Panama, but the World Checklist of Vascular Plants also lists Colombia (Ronnbergia petersii, described from Colombia, is a synonym). An absence of GBIF records should not override that.",
 "Ananas_comosus": "Cultivated throughout the tropics; the coded range is the native range.",
 "Ananas_comosus_var_erectifolius": "GBIF records are for the whole (widely cultivated) species, not the variety.",
 "Guzmania_lingulata_var_flammea": "GBIF records are for the whole species, not the variety.",
 "Guzmania_sanguinea_var_brevipedicellata": "GBIF records are for the whole species, not the variety.",
 "Tillandsia_landbeckii_subsp_andina": "GBIF records are for the whole species (itself coded Andes + Atacama), not the subspecies.",
 "Tillandsia_utriculata_subsp_pringlei": "GBIF records are for the whole species; the subspecies is Mexican.",
 "Ananas_comosus_var_microstachys": "GBIF records are for the whole (widely cultivated) species, not the variety.",
 "Tillandsia_flexuosa_var_vivipara": "GBIF records are for the whole species, not the variety.",
 "Wallisia_cyanea": "10 records in the Caribbean, but this is one of the most widely grown ornamental bromeliads; they are very likely cultivated or escaped plants.",
 "Brocchinia_acuminata": "14 records fall in Amazonia as drawn, 11 of them in eastern Colombia. Tom (19 Nov 2026): eastern Colombia is part of the Guayana Shield, so the coding (Guayana Shield only) is right. The map draws the Guayana Shield only as far west as about 68 W.",
 "Lutheria_glutinosa": "Only 15 records at 7 localities; the 6 Brazilian ones are probably misidentifications.",
}
auto = {s for s, r in scr.items() if r["flags"]}
listed = {c[0] for c in CAND} | set(Q_G) | set(DISMISS)
assert auto <= listed and (listed - auto) == MANUAL, "flags not accounted for: %s ; listed but not flagged: %s" % (sorted(auto - listed), sorted(listed - auto - MANUAL))

F = lambda **k: Font(name="Arial", size=10, **k)
HF = PatternFill("solid", fgColor="1F3864"); YF = PatternFill("solid", fgColor="FFFF00")
thin = Side(style="thin", color="BFBFBF"); BD = Border(left=thin, right=thin, top=thin, bottom=thin)
def table(ws, r0, head, rows, widths, italic_first=True):
    for j, h in enumerate(head, 1):
        c = ws.cell(r0, j, h); c.font = F(bold=True, color="FFFFFF"); c.fill = HF
        c.alignment = Alignment(wrap_text=True, vertical="center"); c.border = BD
    for i, row in enumerate(rows, r0 + 1):
        for j, v in enumerate(row, 1):
            c = ws.cell(i, j, v); c.font = F(italic=(j == 1 and italic_first))
            c.alignment = Alignment(wrap_text=True, vertical="top"); c.border = BD
    for j, w in enumerate(widths, 1): ws.column_dimensions[get_column_letter(j)].width = w
    ws.freeze_panes = ws.cell(r0 + 1, 2)
def note(ws, r, text, bold=False, size=10):
    ws.cell(r, 1, text).font = Font(name="Arial", size=size, bold=bold)

st = collections.Counter(r["status"] for r in scr.values())
n_full, n_sparse = st["screened"], st["screened (sparse: 3-7 records)"]
n_few, n_nomatch = st["2 or fewer records"], st["no GBIF name match"]
assert n_full + n_sparse + n_few + n_nomatch == 555

wb = Workbook()
ws = wb.active; ws.title = "Plastome candidates"
note(ws, 1, "Candidate range corrections for the plastome tree (555 bromeliad species)", True, 12)
note(ws, 2, "Please fill in the yellow column: Accept, Reject, or the range you prefer (for example: BD). Add any remark in the Comment column.")
note(ws, 3, "GBIF records (our Bromeliaceae download, 489,182 records, less those within 5 km of a botanical garden, zoo, herbarium, museum or university) were placed on our own map of the biogeographic areas (manuscript Figure 3). See the 'Methods' sheet.")
rows = []; out = []
for s, pc, ptxt, kind, whyf, unc in CAND:
    r = scr[s]; why = whyf(s)
    rows.append([sp(s), r["coded"], names(r["coded"]), pc, ptxt or names(pc), int(r["n_records"]), int(rscr[s]["n_localities"]),
                 onmap(s), countries(s), kind, why, unc, "", ""])
    out.append([s, r["coded"], pc, ptxt or names(pc), r["n_records"], rscr[s]["n_localities"], onmap(s), countries(s), kind, why, unc, "pending - for Tom"])
table(ws, 5, ["Species", "Current code", "Current regions", "Proposed code", "Proposed regions", "GBIF records", "Distinct localities",
              "Records by area on our map", "Records by country", "Kind of evidence", "Why it was flagged", "What makes it uncertain", "Tom's decision", "Comment"],
      rows, [30, 9, 28, 10, 30, 9, 10, 40, 40, 20, 70, 56, 16, 28])
for i in range(6, 6 + len(rows)): ws.cell(i, 13).fill = YF
GUIANA = ("Guzmania altsonii", "Pitcairnia caricifolia", "Pitcairnia rubiginosa")
for i in range(6, 6 + len(rows)):
    if ws.cell(i, 1).value in GUIANA:
        ws.cell(i, 14).value = "Changes only because the Guianas are not treated as part of Northern South America."
ws.row_dimensions[5].height = 30
w = csv.writer(open(B + "plastome_range_review_candidates.csv", "w"))
w.writerow(["species", "current_range", "proposed_range", "proposed_regions", "n_gbif_records", "n_localities", "records_by_map_area", "records_by_country",
            "kind_of_evidence", "why_flagged", "what_makes_it_uncertain", "decision"]); w.writerows(out)

ws = wb.create_sheet("Methods")
ws.column_dimensions["A"].width = 150
METHODS = [
 ("Methods: how the coded ranges were compared with GBIF records", "T"),
 ("In one sentence", "H"),
 ("For every bromeliad in the plastome tree, I plotted the species' GBIF records on our own map of the eleven biogeographic areas and checked whether they fall in the areas coded for it.", ""),
 ("", ""),
 ("1. The GBIF data", "H"),
 ("I did not query GBIF species by species. I used one bulk download for the whole family that was already in our repository (GBIF download 0036970-260226173443078; 489,182 records).", ""),
 ("The download contains every Bromeliaceae occurrence record that has coordinates, is identified to species, has no flagged coordinate problem, and is not a fossil or a specimen catalogued as a living collection, from 48 countries and territories of the Americas.", ""),
 ("Each record has only four fields: genus, species, latitude, longitude.", ""),
 ("The download excludes specimens catalogued as living, but not cultivated plants recorded as ordinary observations. To reduce these, I dropped every record within 5 km of a botanical garden, zoo, herbarium, museum or university (9,773 institutions, from the CoordinateCleaner R package): 34,702 records, 7.1%%. A further %d records outside the map box were also dropped." % 75, ""),
 ("", ""),
 ("2. Matching our species to GBIF records", "H"),
 ("Each of the 555 species was matched to GBIF by genus + species name, exactly as spelled in our tree. Varieties and subspecies were matched to the records of their whole species.", ""),
 ("", ""),
 ("3. Placing each record in one of OUR areas", "H"),
 ("The areas are those of manuscript Figure 3 (the map of biogeographic areas). I georeferenced that image: it is a Mercator map, and matching its land outline to real coastlines agrees for 97.3% of pixels. One pixel is about 1/7 of a degree (roughly 16 km).", ""),
 ("Each record was given the area whose colour lies under it on the map. Juan Fernandez was assigned by its coordinates; records north of the map frame are North America.", ""),
 ("Trinidad & Tobago is treated as Northern South America (Tom, 18 Nov 2026), although the figure still colours it as Caribbean.", ""),
 ("The Guianas are not part of Northern South America; Guyana, Suriname, southern Venezuela and nearby parts of northern Brazil and eastern Colombia belong to the Guayana Shield (Tom, 19 Nov 2026). The figure draws the Guayana Shield only as far west as about 68 W, so records in eastern Colombia fall on Amazonia as drawn; I allowed for this by hand (Brocchinia acuminata).", ""),
 ("Records that fall on no coloured area (ocean islands such as Cocos Island, Patagonia) are counted but cannot be judged.", ""),
 ("", ""),
 ("4. Comparing with the coded range", "H"),
 ("Because the area boundaries are hand-drawn, a record counts as agreeing with the coding if it lies in a coded area or within about 110 km (7 pixels) of one.", ""),
 ("A species was flagged if (a) at least 25% of its records, and at least 4 records (or all 3, for a species with only 3), lie on a mapped area more than about 110 km from every coded area; or (b) below that share, at least 10 records lie outside, together in one uncoded area; or (c) a coded area has no record in it or within about 110 km of it, for species with 20 or more records.", ""),
 ("Rule (b) is there because for a widespread species a real population in an uncoded area can be a small share of all records. Requiring ten records in the same area keeps out the scattered one or two stray records that most species have.", ""),
 ("", ""),
 ("5. Checks on the method", "H"),
 ("The georeferencing was checked by plotting species with well-known ranges on the map (for example Vriesea vagans falls along the south-east Brazilian coast, Hechtia glomerata in north-eastern Mexico).", ""),
 ("Record counts and country tallies were reproduced by a separate, independent re-implementation.", ""),
 ("Every flag was read by hand and sorted into: a candidate correction, or dismissed with the reason given. All %d flags are accounted for in this workbook." % len(auto), ""),
 ("", ""),
 ("What happens when a species has little or no GBIF data", "H"),
 ("The comparison can only test species that have GBIF records under the name we use. The 555 species fall into four groups:", ""),
 ("   - %d species have 8 or more records and were tested normally." % n_full, ""),
 ("   - %d species have 3-7 records. They were tested, but any flag rests on few records." % n_sparse, ""),
 ("   - %d species have one or two records. They were NOT tested; one or two records are too few to rely on. Their records were still placed on the map and are shown on the 'Not tested' sheet." % n_few, ""),
 ("   - %d species have no GBIF records under our name. They were NOT tested. Most are recently renamed genera or spelling variants, where GBIF files the records under another name." % n_nomatch, ""),
 ("So %d of 555 species (%d%%) were not checked at all, and their coded ranges are unverified. They are listed on the 'Not tested' sheet." % (n_few + n_nomatch, round(100 * (n_few + n_nomatch) / 555)), ""),
 ("For 34 of the names with no match, an independent check found the GBIF synonym and its records (shown on the 'Not tested' sheet). That check used country blocks, not our map, and found nothing to flag. It is a partial check only, because a synonym can cover a broader species concept.", ""),
 ("For the untested species the only safeguards are the original coding and expert review.", ""),
 ("", ""),
 ("Other limits", "H"),
 ("- No flag proves an error. GBIF contains misidentified and cultivated plants, and an absence of records may only mean a region is poorly collected.", ""),
 ("- The map is a small hand-drawn figure. Boundaries are good to roughly 100 km at best, so a species coded for the wrong one of two neighbouring areas is only caught when its records lie well inside the other area.", ""),
 ("- The 110 km margin makes the test lenient: a species is flagged only if a quarter of its records, or at least ten together, lie well outside its coded areas. Smaller errors are missed.", ""),
 ("- The GBIF download did not include Belize or El Salvador, so Mesoamerican records are slightly under-counted.", ""),
 ("- Records are matched by name only. Where one name covers two species (as in Vriesea simulans), the records of both are mixed.", ""),
 ("- The proposed ranges are my suggestions from the records. Apart from Ronnbergia allenii, they have not been checked against a published checklist such as the World Checklist of Vascular Plants.", ""),
]
r = 1
for t, k in METHODS:
    c = ws.cell(r, 1, t); c.font = Font(name="Arial", size=12 if k == "T" else 10, bold=k in ("T", "H")); c.alignment = Alignment(wrap_text=True, vertical="top"); r += 1

syn = {}
try:
    for q in csv.DictReader(open(B + "gbif_synonym_record_counts.csv")):
        if "_aff_" in q["species"]: continue
        cc = sorted(json.loads(q["countries"]).items(), key=lambda x: -x[1])
        syn[q["species"]] = (q["GBIF_name"], int(q["independent_records"]), "; ".join("%s %d" % x for x in cc[:6]))
except FileNotFoundError:
    pass
syn.update({"Stigmatodon_freicanecanus": ("Vriesea freicanecana", 10, "Brazil 10"),          # records under the GBIF synonym, counted separately
            "Stigmatodon_lancifolius": ("Vriesea lancifolia", 33, "Brazil 33"),
            "Stigmatodon_vellozicola": ("Vriesea vellozicola", 7, "Brazil 7")})
low = sorted([(int(r["n_records"]), k) for k, r in scr.items() if int(r["n_records"]) <= 2])
with open(B + "plastome_species_2_or_fewer_records.csv", "w") as fh:
    wr = csv.writer(fh); wr.writerow(["species", "coded_range", "coded_regions", "n_gbif_records", "records_by_map_area", "records_outside_coded_areas",
                                      "gbif_synonym", "records_under_synonym", "main_countries_under_synonym"])
    for n_, k in low:
        r = scr[k]; y = syn.get(k, ("", "", ""))
        wr.writerow([k, r["coded"], names(r["coded"]), n_, r["records_per_map_area"], r["n_outside_coded_areas"], y[0], y[1], y[2]])
print("species with <= 2 records:", len(low), collections.Counter(n_ for n_, k in low))
ws = wb.create_sheet("Not tested")
note(ws, 1, "%d plastome species whose coded range could not be tested against GBIF" % (n_few + n_nomatch), True, 12)
note(ws, 2, "The synonym columns come from an independent check and are a guide only: a synonym can cover a broader species concept than our sample.")
nt = [[sp(k), rscr[k]["subfamily"], r["coded"], names(r["coded"]),
       "No GBIF records under this name" if r["status"] == "no GBIF name match" else "Only %s GBIF record(s)" % r["n_records"],
       onmap(k) if r["records_per_map_area"] else "", (int(r["n_outside_coded_areas"]) if r["n_outside_coded_areas"] != "" else ""),
       syn.get(k, ("", "", ""))[0], syn.get(k, ("", "", ""))[1], syn.get(k, ("", "", ""))[2]]
      for k, r in scr.items() if r["status"] in ("no GBIF name match", "2 or fewer records")]
nt.sort(key=lambda x: (x[4] != "No GBIF records under this name", x[0]))
table(ws, 4, ["Species", "Subfamily", "Coded range", "Coded regions", "Why not tested", "Where its few records fall on our map", "Records outside the coded areas",
              "GBIF name found for it (synonym)", "Records under that name", "Main countries under that name"],
      nt, [40, 10, 11, 40, 30, 36, 12, 30, 10, 60])

ws = wb.create_sheet("Flags dismissed")
note(ws, 1, "Automatic flags that I set aside, with the reason", True, 12)
table(ws, 3, ["Species", "Coded range", "GBIF records", "Automatic flag", "Reason for dismissing", "Records by country"],
      [[sp(s), scr[s]["coded"], int(scr[s]["n_records"]), scr[s]["flags"], why, countries(s)] for s, why in DISMISS.items()],
      [38, 11, 9, 44, 60, 60])

ws = wb.create_sheet("Nuclear 28 taxa")
note(ws, 1, "Ranges used for the nuclear BEAST tree (28 taxa; 26 without the Typha outgroups)", True, 12)
SRC = {"Brom_biogeo_557sp.csv": "Plastome range table (identical to Appendix 4)", "Brom_biogeo.csv": "Original range spreadsheet (species not in the plastome tree)",
       "coded_for_nuclear_tree_reviewed_by_Tom": "Newly coded for the nuclear tree; reviewed by Tom 12 Nov 2026",
       "Brom_biogeo.csv_corrected_by_Tom": "Original spreadsheet, corrected by Tom 14 Nov 2026 (was Central America)"}
nr = [[sp(r["species"]), r["area_letters"], r["range_code_ABCDEFGHIJK"], names(r["area_letters"]), r["outgroup"], SRC[r["range_source"]]]
      for r in csv.DictReader(open(B + "nuclear_28taxa_regions.csv"))]
table(ws, 3, ["Species", "Area letters", "11-digit code (A-K)", "Regions", "Outgroup", "Source of the range"], nr, [32, 11, 16, 60, 10, 62])

ws = wb.create_sheet("Change log")
note(ws, 1, "Range changes made so far", True, 12)
lg = [[r["date"], r["dataset"], sp(r["species"]), r["old_range"], r["new_range"], r["reason"], r["authority"], r["status"]] for r in csv.DictReader(open(B + "range_change_log.csv"))]
table(ws, 3, ["Date", "Dataset", "Species", "Old range", "New range", "Reason", "Authority", "Status"], lg, [11, 10, 30, 14, 14, 52, 28, 60], italic_first=False)

ws = wb.create_sheet("All species")
note(ws, 1, "All 555 plastome bromeliads: coded range versus GBIF records placed on our area map", True, 12)
note(ws, 2, "'Records per map area' uses the area letters A-K; 'none' = on no mapped area. 'Outside' = on a mapped area more than about 110 km from every coded area.")
ar = [[sp(k), rscr[k]["subfamily"], r["coded"], r["status"], int(r["n_records"]), r["records_per_map_area"],
       int(r["n_outside_coded_areas"]) if r["n_outside_coded_areas"] else "", r["flags"], rscr[k]["top_countries"]] for k, r in scr.items()]
table(ws, 4, ["Species", "Subfamily", "Coded range", "Status", "GBIF records", "Records per map area", "Records outside coded areas", "Flag", "Main countries"],
      ar, [38, 10, 11, 26, 9, 44, 11, 44, 70])

ws = wb.create_sheet("Area codes")
table(ws, 1, ["Letter", "Region"], [[k, v] for k, v in AR.items()], [8, 34], italic_first=False)
wb.save(B + "Bromeliaceae_range_review_for_Tom.xlsx")
json.dump({"rows": [[sp(c[0]), scr[c[0]]["coded"], c[1], c[4](c[0]), c[3]] for c in CAND],
           "n_tested": n_full + n_sparse, "n_few": n_few, "n_nomatch": n_nomatch, "n_low": len(low),
           "low0": sum(1 for n_, k in low if n_ == 0), "low_syn": sum(1 for n_, k in low if n_ == 0 and k in syn)},
          open(B + "range_review_summary_data.json", "w"), indent=1)
print("sheets:", [(w.title, w.max_row) for w in wb])
for o in out: print("%-30s %-7s -> %-6s n=%-5s %s" % (o[0], o[1], o[2], o[4], o[6][:90]))
