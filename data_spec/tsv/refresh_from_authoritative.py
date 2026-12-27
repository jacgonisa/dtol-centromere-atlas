#!/usr/bin/env python3
"""refresh_from_authoritative.py — refresh the model TSVs from the authoritative source tables.

Rebuilds the satellite + HOR data in species.tsv / sat_families.tsv from Piotr's Nov-2026
authoritative tables (the single source of truth for centromeric-satellite & HOR metrics):
  - sat_bp_gc_count_data.csv : per-family satellite count / monomer length / GC  (satellite==TRUE only)
  - cen_families_Nov2026.csv : HOR score + regimentation (dominant family = highest count_total)

Updates, per species (matched by ToLID prefix):
  sat_families.tsv  : one row per centromeric satellite family (n, bp, width, gc, trash_fam)
                      -> the converter derives sat_monomer / sat_totbp / sat_gc / n_sat_fam
  species.tsv       : sat_pct  = 100 * sum(family bp) / chromosome length  (satellite segment of the
                                 stacked-genome ring); species Piotr marks satellite==FALSE get
                                 sat_pct and rep_seq cleared (no centromeric satellite)
                      hor_regimentation, hor_score  (dominant family; blank for Holocentric)

  te_mb, te_pct      Piotr's CAP TE summary (24 Dec 2026), ../sources/cap_te_classes_20261224.tsv:
                      union bp of CAP TE classes 1-13 over chromosome length
  te_composition.tsv  the same file: 5 TE groups + 13 TE classes per species (union bp, % chromosome length)
  gene_mb, gene_pct   Zenodo annotation bundles (record 25415517, archive re-uploaded 26 Dec 2026;
                      concept doi:10.5281/zenodo.24087909), ../sources/zenodo_25415517_te_gene.tsv:
                      union bp of Helixer v0.3 genes / fai_bp

Everything else (name, taxonomy, genome size/GC, architecture, CENP-A) is left untouched.

Then run:  python3 tsv_to_json.py . ../frozen/paper_325sp_v1.1.nwk ../../tree_data.json
"""
import csv, re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
NOV  = Path("/home/jg2070/Desktop/dtol_review_August/November2026_finalsubmission_files")
SAT  = NOV/"sat_bp_gc_count_data.csv"
CF   = NOV/"cen_families_Nov2026.csv"
pfx  = lambda s: re.sub(r'[0-9].*$', '', str(s).lower())
ALIAS = {}                               # tree tips use the Zenodo bundle assemblies since paper_325sp_v1.1
remap = lambda s: ALIAS.get(pfx(s), pfx(s))

# ── satellite families + chromosome length, grouped by species prefix ──
fams, chrlen, nosat = {}, {}, set()
for r in csv.DictReader(open(SAT)):
    p = remap(r["fasta_name"])
    if r["satellite"] != "TRUE": nosat.add(p); continue
    n = int(round(float(r["satellite.count"]))); w = float(r["satellite.mean.length"])
    fams.setdefault(p, []).append({"fam": r["trash.name"], "n": n,
        "bp": int(round(n*w)), "width": int(round(w)), "gc": round(float(r["satellite.GC"]), 1),
        "trash_fam": r["trash.name"]})
    chrlen[p] = float(r["Chromosome.length.bp."])

# ── HOR: dominant family (highest count_total) per species prefix ──
hor = {}
for r in csv.DictReader(open(CF)):
    if not r["fasta"] or r["fasta"].lower().startswith("gca_"): continue   # skip human benchmark
    p = remap(r["fasta"])
    try: c = float(r["count_total"])
    except ValueError: c = 0.0
    if p not in hor or c > hor[p][0]:
        hor[p] = (c, r["HOR_score"], r["regimentation_score"], r["is_holocentric"])
numf = lambda v: "" if v in ("", "NA", None) else round(float(v), 2)

# ── patch species.tsv ──
sp = list(csv.DictReader(open(HERE/"species.tsv", newline=""), delimiter="\t"))
cols = list(sp[0].keys())
for row in sp:                                          # hygiene: trimmed text, unwrapped sequences
    for c in cols: row[c] = row[c].strip()
    row["rep_seq"] = row["rep_seq"].replace("\\n", "").replace("\n", "")
# ── gene content from the Zenodo bundles (union bp / chromosome length) ──
# Since paper_325sp_v1.1 every tree tip is the bundle's assembly (exact match).
TEG = {}
for r in csv.DictReader(open(HERE.parent/"sources/zenodo_25415517_te_gene.tsv"), delimiter="\t"):
    TEG[remap(r["asm"])] = r
n_te = 0
for row in sp:
    t = TEG.get(pfx(row["species_id"]))
    if not t: continue
    L = float(t["fai_bp"])
    row["gene_mb"], row["gene_pct"] = round(int(t["gene_bp"])/1e6, 2), round(100*int(t["gene_bp"])/L, 2)

# ── TE content + composition from Piotr's CAP TE summary (union bp, 24 Dec 2026) ──
# ../sources/cap_te_classes_20261224.tsv = his <species_id>_CAP_TE_classes.csv files stacked.
# te_mb / te_pct = row "all TEs (CAP classes 1-13)"; te_composition.tsv = his 5 groups + 13 TE classes.
CAP_TE = {}
for r in csv.DictReader(open(HERE.parent/"sources/cap_te_classes_20261224.tsv"), delimiter="\t"):
    CAP_TE.setdefault(r["species_id"], []).append(r)
TE_CLASSES = {str(i) for i in range(1, 14)}             # CAP classes 1-13 are TEs (14 likely not TEs, 15 satellites)
comp = []
for row in sp:
    R = CAP_TE.get(row["species_id"])
    if not R: row["te_mb"] = row["te_pct"] = ""; continue
    tot = next(r for r in R if r["level"] == "total" and r["group"].startswith("all TEs"))
    row["te_mb"], row["te_pct"] = round(int(tot["bp"])/1e6, 2), round(float(tot["pct_of_chromosome_length"]), 2)
    for r in R:
        if r["level"] == "group" or (r["level"] == "class" and r["CAP_class"] in TE_CLASSES):
            comp.append({"species_id": row["species_id"], "level": r["level"], "group": r["group"],
                         "class": r["class"] if r["level"] == "class" else "", "bp": int(r["bp"]),
                         "pct": round(float(r["pct_of_chromosome_length"]), 3)})
    n_te += 1
with open(HERE/"te_composition.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["species_id","level","group","class","bp","pct"], delimiter="\t",
                       lineterminator="\n"); w.writeheader(); w.writerows(comp)
n_sat = n_hor = n_clear = 0
for row in sp:
    p = pfx(row["species_id"])
    if p in fams:                                       # sat_pct from new data (ChrOnly denom)
        tot = sum(f["bp"] for f in fams[p])
        row["sat_pct"] = round(100*tot/chrlen[p], 2) if chrlen.get(p) else row["sat_pct"]
        n_sat += 1
    elif p in nosat:                                    # Piotr: no centromeric satellite -> clear
        if row["sat_pct"] or row["rep_seq"]: n_clear += 1
        row["sat_pct"] = row["rep_seq"] = ""            # legacy values (would draw a ghost satellite segment)
    row["hor_regimentation"] = row["hor_score"] = ""    # all HOR originates from cen_families -> reset
    if p in hor and row["arch"] != "Holocentric":
        _, hs, rs, _ = hor[p]
        row["hor_regimentation"], row["hor_score"] = numf(rs), numf(hs); n_hor += 1

with open(HERE/"species.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(sp)

# ── rebuild sat_families.tsv ──
sid_by_pfx = {pfx(r["species_id"]): r["species_id"] for r in sp}
sf_cols = ["species_id","fam","n","bp","width","gc","trash_fam"]
with open(HERE/"sat_families.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=sf_cols, delimiter="\t", lineterminator="\n"); w.writeheader()
    nrows = 0
    for p, fl in fams.items():
        sid = sid_by_pfx.get(p)
        if not sid: continue
        for fam in sorted(fl, key=lambda x: (-x["n"], -x["bp"])):
            w.writerow({"species_id": sid, **{k: fam[k] for k in ("fam","n","bp","width","gc","trash_fam")}})
            nrows += 1

print(f"species.tsv: sat_pct set for {n_sat} spp, HOR set for {n_hor} spp (non-holo, dominant family)")
print(f"species.tsv: genes from Zenodo bundles; TE content + te_composition.tsv ({len(comp)} rows) from CAP TE summary for {n_te} spp")
print(f"species.tsv: cleared legacy sat_pct/rep_seq for {n_clear} spp Piotr marks satellite==FALSE")
print(f"sat_families.tsv: {nrows} family rows across {len(fams)} species")
