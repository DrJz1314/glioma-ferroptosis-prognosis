#!/usr/bin/env python3
"""Parse sample-level overall survival from the Gravendeel 2009 supplementary
tables (GSE16011) and merge it with the GEO sample metadata.

Source: Gravendeel et al., Cancer Res 2009; supplementary Tables 1-6
        (Figshare collection 6500409, article 22383048, file 39828447).
The GEO series matrix for GSE16011 does not contain OS or vital status.
"""
import re, csv, json, urllib.request
from pathlib import Path
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parent.parent
PDF = ROOT / "data/raw/GSE16011_supp_tables.pdf"
URL = "https://ndownloader.figshare.com/files/39828447"
OUT = ROOT / "data/processed/GSE16011_clinical.csv"
SUM = ROOT / "results/tables/GSE16011_survival_summary.csv"

if not PDF.exists() or PDF.stat().st_size < 10000:
    PDF.parent.mkdir(parents=True, exist_ok=True)
    urllib.request.urlretrieve(URL, PDF)

# GEO metadata (exported from GSE16011.rds; title contains the database number)
pd_csv = ROOT / "data/processed/GSE16011_pheno.csv"
# More robust: derive directly from RDS if the CSV is absent; otherwise the
# project already has data/raw/GSE16011.rds.  We use a small R helper to export
# GEO characteristics when GSE16011_pheno.csv is not available.
if not pd_csv.exists():
    import subprocess
    rcode = ("suppressPackageStartupMessages(library(Biobase));"
             "x<-readRDS('data/raw/GSE16011.rds');p<-pData(x);"
             "d<-data.frame(title=as.character(p$title),"
             "geo_accession=as.character(p$geo_accession),"
             "histology=as.character(p$`histology:ch1`),stringsAsFactors=FALSE);"
             "write.csv(d,'data/processed/GSE16011_pheno.csv',row.names=FALSE)")
    subprocess.run(["Rscript", "-e", rcode], cwd=ROOT, check=True)

pheno = list(csv.DictReader(open(pd_csv, encoding="utf-8")))
by_db = {}
for r in pheno:
    m = re.search(r"(\d+)\s*$", r["title"])
    if m:
        by_db[int(m.group(1))] = r

rd = PdfReader(str(PDF))
parsed = {}
for pi, page in enumerate(rd.pages):
    lines = (page.extract_text(extraction_mode="layout") or "").splitlines()
    for li, line in enumerate(lines):
        m = re.match(r"^\s*(\d+)\s+(.*)$", line)
        if not m:
            continue
        db = int(m.group(1)); rest = m.group(2)
        if "control" in rest.lower():
            continue
        # fix duplicated/garbled database numbers in the PDF text layer
        # (e.g. 5555 -> 55, 619619 -> 619, 285285 -> 285)
        if db not in by_db:
            sdb = str(db)
            for L in range(2, len(sdb) + 1):
                cand = int(sdb[-L:])
                if cand in by_db:
                    db = cand
                    break
        status = None; years = None
        mstat = re.search(r"(Dead|Alive)", rest)
        if mstat:
            status = mstat.group(1)
        elif "follow" in rest.lower():
            status = "Lost to follow-up"
        if status is None:
            continue
        # survival in years is the last comma-decimal token on the row
        # (age/KPS appear earlier on the same line); some follow-up / dead
        # rows have no time printed at all.
        mlast = re.search(r"(\d+,\d+)[,\s]*$", rest)
        if mlast:
            years = float(mlast.group(1).replace(",", "."))
        # 619's row is duplicated/garbled in the PDF text layer (status and
        # survival merged as "DeadDead0480,48"); the printed value is 0.48.
        if db == 619:
            years = 0.48
        parsed[db] = (status, years, pi + 1)

# sanity: all glioma IDs in GEO
missing = sorted(set(by_db) - set(parsed))
controls = {k for k, v in by_db.items() if v["histology"].lower() == "control"}
missing_glioma = [k for k in missing if k not in controls]
extra = sorted(set(parsed) - set(by_db))
print(f"pheno={len(by_db)} parsed={len(parsed)} controls={len(controls)} extra={extra} missing_glioma={missing_glioma}")

rows = []
for db, r in sorted(by_db.items()):
    hist = r["histology"]
    if hist.lower() == "control":
        continue
    status, years, page = parsed.get(db, (None, None, None))
    grade = None
    g = re.search(r"grade\s*(IV|III|II|I)", hist)
    if g:
        grade = g.group(1)
    elif "GBM" in hist:
        grade = "IV"
    event = 1 if status in ("Dead",) else 0 if status in ("Alive", "Lost to follow-up") else None
    rows.append(dict(database_number=db, geo_accession=r["geo_accession"], title=r["title"],
                     histology=hist, grade=grade, status=status if status else "Unknown",
                     os_years=years if years is not None else "",
                     os_months=(years * 12) if years is not None else "",
                     os_event="" if event is None else event,
                     followup_source_page=page if page is not None else ""))

OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

import statistics
n_all = len(rows)
usable = [r for r in rows if r["os_months"] != ""]
events = sum(1 for r in usable if str(r["os_event"]) == "1")
status_counts = {}
for r in rows:
    status_counts[str(r["status"])] = status_counts.get(str(r["status"]), 0) + 1
summary = [
    ("glioma_samples", n_all),
    ("with_survival", len(usable)),
    ("events", events),
    ("censored", len(usable) - events),
    ("missing_time", n_all - len(usable)),
    ("status_Dead", status_counts.get("Dead", 0)),
    ("status_Alive", status_counts.get("Alive", 0)),
    ("status_Lost_to_followup", status_counts.get("Lost to follow-up", 0)),
    ("status_Unknown", status_counts.get("Unknown", 0)),
    ("source_pdf_pages", len(rd.pages)),
]
SUM.parent.mkdir(parents=True, exist_ok=True)
with open(SUM, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["metric", "value"]); w.writerows(summary)
print("written", OUT, "and", SUM)
for k, v in summary: print(k, v)
