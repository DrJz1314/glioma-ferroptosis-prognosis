#!/usr/bin/env python3
"""Check key numbers and stale phrases across manuscript-facing deliverables.
Outputs results/tables/numbers_consistency_report.csv and results/logs/numbers_consistency.log.
Exit code 1 if any check fails.
"""
import re, sys, csv, os
from pathlib import Path
from docx import Document
import openpyxl

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "tables" / "numbers_consistency_report.csv"
LOG = ROOT / "results" / "logs" / "numbers_consistency.log"

forbidden = [
    "four independent cohorts", "four external cohorts", "four independent external",
    "0.858", "220 (138)", "401 (209)", "GSE16011 (GPL570)",
    "GSE16011 was not used", "Back-up cohort (not used)", "Not analysed",
    "excluded from main validation", "OS not available in GEO metadata", "KIF20A, TIMP1, CAPG and STEAP3 protein", "standardized with TCGA training parameters", "standardised with TCGA training parameters", "age, sex and grade HR 1.47", "95 drugs more sensitive and 103 drugs more resistant",
    "13,362", "complete selection", "intercept-only", "including core genes and 0.445",
]
required = {
    "论文完整投稿稿.docx": [
        "five independent cohorts", "GSE16011 (GPL8542)", "271 (238)", "0.707",
        "272", "0.854", "0.848", "0.850", "0.445", "0.486", "0.900",
        "160 of 198", "72 were predicted to be more sensitive", "88 more resistant", "age and sex HR 1.47", "GLS2 protein abundances", "numbers_manifest.csv", "DepMap", "CPTAC", "GSE236253",
        "KIF20A was a dependency", "1.37", "0.014", "6,707", "23,520", "4.81", "0.263", "0.703",
    ],
    "论文Methods与Results草稿.docx": ["five independent", "GSE16011", "0.707", "272", "0.854", "DepMap", "CPTAC", "GSE236253", "2.17 Orthogonal", "3.9 Orthogonal", "23,520", "pseudobulk"],
    "论文Introduction与Discussion草稿.docx": ["GSE16011", "DepMap", "CPTAC", "GSE236253"],
    "README.md": ["numbers_manifest.csv", "271", "272", "0.707", "50_check_numbers_consistency.py", "136 个来源 CSV", "S1-S27", "Fig9_Orthogonal_validation", "S1–S10"],
}
docs = {
    "论文完整投稿稿.docx": ROOT / "论文完整投稿稿.docx",
    "论文Methods与Results草稿.docx": ROOT / "论文Methods与Results草稿.docx",
    "论文Introduction与Discussion草稿.docx": ROOT / "论文Introduction与Discussion草稿.docx",
    "README.md": ROOT / "README.md",
}

def docx_text(path):
    d = Document(path)
    parts = [p.text for p in d.paragraphs]
    for t in d.tables:
        for row in t.rows:
            for c in row.cells:
                parts.append(c.text)
    return "\n".join(parts)

rows = []
def add(file, check, ok, detail):
    rows.append({"file": file, "check": check, "status": "PASS" if ok else "FAIL", "detail": detail})

texts = {}
for name, path in docs.items():
    if not path.exists():
        add(name, "exists", False, str(path)); continue
    texts[name] = docx_text(path) if path.suffix == ".docx" else path.read_text(encoding="utf-8")
    add(name, "exists", True, "")

for name, txt in texts.items():
    for pat in forbidden:
        add(name, f"forbidden:{pat}", pat not in txt, "" if pat not in txt else "stale phrase found")
    for pat in required.get(name, []):
        add(name, f"required:{pat}", pat in txt, "" if pat in txt else "required value/phrase missing")

# Excel checks
xlsx = ROOT / "Supplementary_Tables_S1-S27.xlsx"
if xlsx.exists():
    wb = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
    names = wb.sheetnames
    expected_sheets = ["Contents", "S1_QC_probe_annotation", "S6_Clinical_independence", "S7_Single_cell_annotation", "S24_Nested_CV", "S25_DepMap_dependency", "S26_CPTAC_validation", "S27_GSE236253_erastin"]
    add(xlsx.name, "sheet_count_28", len(names) == 28, f"{len(names)} sheets")
    for s in expected_sheets:
        add(xlsx.name, f"sheet_exists:{s}", s in names, "")
    found_16011 = False; found_zero = False; found_manifest = False; found_cptac = False; found_depmap = False; found_gse = False
    for sn in names:
        ws = wb[sn]
        for i, row in enumerate(ws.iter_rows(values_only=True)):
            for v in row:
                if v is None: continue
                sv = str(v)
                if "GSE16011" in sv: found_16011 = True
                if "zero_sensitivity" in sv or "zero-time" in sv: found_zero = True
                if "numbers_manifest" in sv: found_manifest = True
                if "CPTAC" in sv: found_cptac = True
                if "DepMap" in sv: found_depmap = True
                if "GSE236253" in sv: found_gse = True
    add(xlsx.name, "contains:GSE16011", found_16011, "")
    add(xlsx.name, "contains:zero_sensitivity", found_zero, "")
    add(xlsx.name, "contains:numbers_manifest", found_manifest, "")
    add(xlsx.name, "contains:CPTAC", found_cptac, "")
    add(xlsx.name, "contains:DepMap", found_depmap, "")
    add(xlsx.name, "contains:GSE236253", found_gse, "")
    wb.close()
else:
    add(xlsx.name, "exists", False, str(xlsx))

# manifest file sanity
man = ROOT / "results" / "tables" / "numbers_manifest.csv"
if man.exists():
    n = sum(1 for _ in open(man, encoding="utf-8")) - 1
    add(man.name, "manifest_rows>=170", n >= 170, f"{n} rows")
else:
    add(man.name, "exists", False, str(man))

fail = [r for r in rows if r["status"] == "FAIL"]
OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=["file", "check", "status", "detail"])
    w.writeheader(); w.writerows(rows)
LOG.parent.mkdir(parents=True, exist_ok=True)
with open(LOG, "w", encoding="utf-8") as f:
    for r in rows:
        f.write(f"{r['status']}\t{r['file']}\t{r['check']}\t{r['detail']}\n")
    f.write(f"\nTOTAL {len(rows)} checks, FAIL {len(fail)}\n")
    for r in fail: f.write(f"FAIL {r['file']}: {r['check']} {r['detail']}\n")
print(f"checks={len(rows)} pass={len(rows)-len(fail)} fail={len(fail)} -> {OUT}")
for r in fail: print("FAIL", r)
sys.exit(1 if fail else 0)
