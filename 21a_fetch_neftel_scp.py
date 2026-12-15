#!/usr/bin/env python3
"""Fetch GSE131928 (Neftel 2019) single-cell data via Broad Single Cell Portal API (SCP393).

Why via API: the GEO processed TPM file is ~311 MB and NCBI HTTPS is very slow from this host.
SCP393 is the same published dataset (7930 cells, 28 tumours) and exposes per-gene expression
through /studies/SCP393/expression/morpheus, so only the genes needed for this study are pulled.

Outputs:
  data/raw/neftel_scp/batch_*.json         raw API responses (cached; reruns skip completed batches)
  data/raw/neftel_scp/scp393_cluster.json  cell coordinates + author cell-class labels
  data/processed/neftel_cells.csv          cell id, author class (CellAssignment), tSNE x/y
  data/processed/neftel_expr_selected.csv.gz  expression matrix (genes x cells)
  data/processed/neftel_genes.csv          gene list with source (core / FerrDb)
"""
import csv, gzip, json, os, subprocess, time, urllib.parse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw", "neftel_scp")
PROC = os.path.join(ROOT, "data", "processed")
os.makedirs(RAW, exist_ok=True)
BASE = "https://singlecell.broadinstitute.org/single_cell/api/v1/studies/SCP393"

def curl_json(url, cache):
    if os.path.exists(cache) and os.path.getsize(cache) > 1000:
        try:
            with open(cache) as fh:
                return json.load(fh)
        except Exception:
            pass
    for attempt in range(1, 5):
        p = subprocess.run(["curl", "-sL", "--max-time", "240", url], capture_output=True)
        try:
            j = json.loads(p.stdout)
            with open(cache, "wb") as fh:
                fh.write(p.stdout)
            return j
        except Exception:
            time.sleep(5 * attempt)
    raise RuntimeError("failed: " + url[:200])

# 1. explore metadata: gene universe
explore = curl_json(BASE + "/explore", os.path.join(RAW, "scp393_explore.json"))
uniq = set(explore["uniqueGenes"])

core = ["KIF20A", "TIMP1", "CAPG", "HOTAIR", "STEAP3", "GALNT14", "GLS2"]
ferr = [r["Symbol"] for r in csv.DictReader(open(os.path.join(ROOT, "data", "metadata", "ferrdb_gene_set.csv")))]
ferr = [g for g in ferr if g in uniq]
genes = core + [g for g in ferr if g not in core]
print("core", sum(g in uniq for g in core), "/7; FerrDb detected", len(ferr), "total genes", len(genes))

# 2. cell coordinates + labels
cl = curl_json(BASE + "/clusters/tSNE?annotation_name=CellAssignment&annotation_type=group&annotation_scope=study",
               os.path.join(RAW, "scp393_cluster.json"))
cd = cl["data"]
cells = cd["cells"]
labels = cd["annotations"]
xs, ys = cd["x"], cd["y"]
print("cells", len(cells), "clusters", {k: labels.count(k) for k in sorted(set(labels))})

# 3. fetch expression in batches, preserving gene order
BATCH = 40
mat = {}
for start in range(0, len(genes), BATCH):
    chunk = genes[start:start + BATCH]
    params = {"cluster": "tSNE", "annotation_name": "CellAssignment", "annotation_type": "group",
              "annotation_scope": "study", "genes": ",".join(chunk)}
    url = BASE + "/expression/morpheus?" + urllib.parse.urlencode(params)
    cache = os.path.join(RAW, f"batch_{start//BATCH:02d}.json")
    j = curl_json(url, cache)
    ids = j["rowMetadataModel"]["vectors"][0]["array"]
    arr = j["seriesArrays"][0]
    assert j["columns"] == len(cells) and len(arr) == len(ids), (j["rows"], j["columns"])
    for g, row in zip(ids, arr):
        mat[g] = row
    print(f"batch {start//BATCH:02d}: {len(chunk)} genes ok", flush=True)

assert all(g in mat for g in genes)

# 4. save cell metadata + expression matrix
with open(os.path.join(PROC, "neftel_cells.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["cell", "CellAssignment", "tSNE_1", "tSNE_2"])
    for i, c in enumerate(cells):
        w.writerow([c, labels[i], f"{xs[i]:.4f}", f"{ys[i]:.4f}"])

with gzip.open(os.path.join(PROC, "neftel_expr_selected.csv.gz"), "wt", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["gene"] + cells)
    for g in genes:
        w.writerow([g] + [f"{v:.3f}" for v in mat[g]])

with open(os.path.join(PROC, "neftel_genes.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["gene", "source"])
    for g in genes:
        w.writerow([g, "core" if g in core else "FerrDb"])

print("saved:", os.path.join(PROC, "neftel_expr_selected.csv.gz"))
