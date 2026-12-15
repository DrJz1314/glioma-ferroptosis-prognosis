#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Assemble the 11 main figures (Fig. 1-11) from existing result figures.
Requires Pillow. Workflow diagram for Fig. 1 is drawn here; other panels are
trimmed, rescaled and labelled with panel letters A-D.
Outputs: results/figures_main/Fig01_workflow.png ... Fig11_perturbation.png
"""
from PIL import Image, ImageDraw, ImageFont, ImageChops
import os, math

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
FIG = os.path.join(ROOT, "results", "figures")
OUT = os.path.join(ROOT, "results", "figures_main")
os.makedirs(OUT, exist_ok=True)

FONT_B = "/System/Library/Fonts/Supplemental/Arial Bold.ttf"
FONT_R = "/System/Library/Fonts/Supplemental/Arial.ttf"

def font(path, size):
    try:
        return ImageFont.truetype(path, size)
    except Exception:
        return ImageFont.load_default()

def trim(img, pad=18, thresh=249):
    img = img.convert("RGB")
    bg = Image.new("RGB", img.size, (255, 255, 255))
    diff = ImageChops.difference(img, bg).convert("L")
    # threshold: anything darker than thresh counts as content
    mask = diff.point(lambda p: 255 if p < thresh else 0)
    bbox = mask.getbbox()
    if not bbox:
        return img
    l, t, r, b = bbox
    l = max(0, l - pad); t = max(0, t - pad)
    r = min(img.width, r + pad); b = min(img.height, b + pad)
    return img.crop((l, t, r, b))

def load_fig(name):
    im = Image.open(os.path.join(FIG, name))
    if im.mode in ("RGBA", "LA"):
        bg = Image.new("RGB", im.size, (255, 255, 255))
        bg.paste(im, mask=im.split()[-1])
        im = bg
    return trim(im)

def compose(out_name, rows, W=2400, gap=44, margin=30, label_h=96, label_size=72):
    """rows: list of (list_of_(label, filename, weight), max_row_height)"""
    d = ImageDraw.Draw(Image.new("RGB", (10, 10), "white"))
    lab_f = font(FONT_B, label_size)
    # compute layout
    rendered = []
    inner_w = W - 2 * margin
    for row, max_h in rows:
        n = len(row)
        weights = [p[2] for p in row]
        total_w = sum(weights)
        usable = inner_w - gap * (n - 1)
        cells = []
        fitted_height = 0
        for (label, fname, w), wt in zip(row, weights):
            cw = usable * wt / total_w
            im = load_fig(fname)
            scale = min(cw / im.width, max_h / im.height)
            nw, nh = max(1, int(im.width * scale)), max(1, int(im.height * scale))
            im2 = im.resize((nw, nh), Image.LANCZOS)
            cells.append((label, im2, cw))
            fitted_height = max(fitted_height, nh)
        rendered.append((cells, fitted_height + label_h))
    H = 2 * margin + sum(r[1] for r in rendered) + gap * (len(rendered) - 1)
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    y = margin
    for cells, rh in rendered:
        # cell x positions
        n = len(cells)
        weights = [p[2] for p in rows[rendered.index((cells, rh))][0]] if False else None
        # recompute widths from cells list stored earlier: we need original weights
        # store widths implicitly: evenly using weights not available; recompute from cells' cw
        # cells tuple (label, im, cw)
        total_cw = sum(c[2] for c in cells) + gap * (n - 1)
        usable = W - 2 * margin
        scale_w = usable / total_cw
        x = margin
        for label, im, cw in cells:
            cell_w = cw * scale_w
            # label
            draw.text((int(x) + 4, int(y) + 4), label, font=lab_f, fill=(0, 0, 0))
            # image centered horizontally and vertically within cell after label
            avail_h = rh - label_h
            ix = int(x + (cell_w - im.width) / 2)
            iy = int(y + label_h + (avail_h - im.height) / 2)
            canvas.paste(im, (ix, iy))
            x += cell_w + gap
        y += rh + gap
    canvas.save(os.path.join(OUT, out_name), dpi=(300, 300))
    print("saved", out_name, canvas.size)

# ---------------- Figure 1: workflow ----------------
def rounded_box(draw, xy, r=26, fill=(241, 245, 251), outline=(31, 56, 100), width=4):
    draw.rounded_rectangle(xy, radius=r, fill=fill, outline=outline, width=width)

def center_text(draw, cx, y, text, fnt, fill=(20, 30, 50)):
    w = draw.textlength(text, font=fnt)
    draw.text((cx - w / 2, y), text, font=fnt, fill=fill)

def arrow_down(draw, x, y1, y2, color=(31, 56, 100), width=6):
    draw.line([(x, y1), (x, y2 - 14)], fill=color, width=width)
    draw.polygon([(x - 16, y2 - 20), (x + 16, y2 - 20), (x, y2)], fill=color)

def draw_workflow():
    W, H = 2400, 1980
    im = Image.new("RGB", (W, H), (255, 255, 255))
    d = ImageDraw.Draw(im)
    f_title = font(FONT_B, 74)
    f_box = font(FONT_B, 42)
    f_sub = font(FONT_R, 29)
    f_small = font(FONT_B, 32)
    dark = (22, 40, 70)
    blue = (31, 56, 100)
    center_text(d, W/2, 38, "Study workflow", f_title, dark)

    # Step 1
    rounded_box(d, (320, 160, 2080, 350))
    center_text(d, W/2, 180, "1. Data acquisition", f_box, blue)
    center_text(d, W/2, 242, "TCGA (n = 658)  ·  CGGA (n = 622)  ·  GEO (GSE4290, GSE147352, GSE50161, GSE13041, GSE83300)", f_sub)
    center_text(d, W/2, 288, "FerrDb v2 (564 ferroptosis-related genes)  ·  GDSC2  ·  CellChatDB", f_sub)
    arrow_down(d, W/2, 350, 430)

    # Step 2
    rounded_box(d, (400, 430, 2000, 575))
    center_text(d, W/2, 450, "2. Quality control and preprocessing", f_box, blue)
    center_text(d, W/2, 512, "Probe annotation  ·  log2 transformation  ·  sample filtering  ·  cross-platform symbol harmonisation", f_sub)
    arrow_down(d, W/2, 575, 655)

    # Step 3 two boxes
    rounded_box(d, (250, 655, 1150, 845))
    center_text(d, 700, 675, "Differential expression", f_box, blue)
    center_text(d, 700, 735, "GSE4290 (2,649 DEGs) · GSE147352 · GSE50161", f_sub)
    center_text(d, 700, 780, "→ 1,626 high-confidence DEGs", f_sub)
    rounded_box(d, (1250, 655, 2150, 845))
    center_text(d, 1700, 675, "WGCNA co-expression", f_box, blue)
    center_text(d, 1700, 735, "157 tumours · 4 modules", f_sub)
    center_text(d, 1700, 780, "221 hub genes (|kME| ≥ 0.8, |GS| ≥ 0.5)", f_sub)
    # arrows converge
    d.line([(700, 845), (700, 900), (W/2, 900)], fill=blue, width=6)
    d.line([(1700, 845), (1700, 900), (W/2, 900)], fill=blue, width=6)
    arrow_down(d, W/2, 900, 985)

    # Step 4
    rounded_box(d, (320, 985, 2080, 1150))
    center_text(d, W/2, 1005, "3. Candidate prioritisation", f_box, blue)
    center_text(d, W/2, 1063, "High-confidence DEGs  ∩  WGCNA hubs  ∩  FerrDb = 41 candidate genes", f_sub)
    center_text(d, W/2, 1104, "LASSO-Cox / random forest / XGBoost + bootstrap → 7 core genes (6-gene model)", f_sub)
    arrow_down(d, W/2, 1150, 1230)

    # Step 5
    rounded_box(d, (320, 1230, 2080, 1385))
    center_text(d, W/2, 1250, "4. Prognostic model and validation", f_box, blue)
    center_text(d, W/2, 1312, "Cox-LASSO model (training C-index 0.857)  ·  4 external cohorts  ·  clinical/molecular independence", f_sub)
    center_text(d, W/2, 1354, "calibration & decision curves  ·  proportional-hazards sensitivity analyses", f_sub)

    # downstream label and boxes
    arrow_down(d, W/2, 1385, 1455)
    center_text(d, W/2, 1458, "5. Mechanistic and translational characterisation", f_small, blue)

    # 5 boxes: row1 3 boxes, row2 2 boxes
    boxes1 = [
        (110, 1530, 790, 1730, "Single-cell localisation",
         ["GSE84465 (3,542 cells) · GSE131928 (7,930 cells)",
          "core-gene lineage and malignant-cell ferroptosis association"]),
        (860, 1530, 1540, 1730, "Immune microenvironment",
         ["ssGSEA · MCP-counter · xCell",
          "immune-checkpoint gene expression"]),
        (1610, 1530, 2290, 1730, "Perturbation & radiotherapy resistance",
         ["RSL3 (GSE243848) · hypoxia (GSE273549)",
          "radioresistant U251MG / shIFI16 (GSE274090)"]),
    ]
    for x1, y1, x2, y2, title, lines in boxes1:
        rounded_box(d, (x1, y1, x2, y2), fill=(248, 250, 253))
        center_text(d, (x1 + x2) / 2, y1 + 18, title, font(FONT_B, 30), blue)
        for i, line in enumerate(lines):
            center_text(d, (x1 + x2) / 2, y1 + 74 + i * 44, line, font(FONT_R, 24))

    boxes2 = [
        (340, 1785, 1150, 1945, "Drug sensitivity & target enrichment",
         ["GDSC2 / oncoPredict · DGIdb and Enrichr",
          "target-expression direction of candidate drugs"]),
        (1250, 1785, 2060, 1945, "Cell–cell communication",
         ["CellChat in GSE84465",
          "full cell atlas and ferroptosis-high vs -low strata"]),
    ]
    for x1, y1, x2, y2, title, lines in boxes2:
        rounded_box(d, (x1, y1, x2, y2), fill=(248, 250, 253))
        center_text(d, (x1 + x2) / 2, y1 + 12, title, font(FONT_B, 30), blue)
        for i, line in enumerate(lines):
            center_text(d, (x1 + x2) / 2, y1 + 68 + i * 40, line, font(FONT_R, 24))

    # small arrows from central label row to bottom boxes (downward)
    for cx in (450, 1200, 1950, 745, 1655):
        pass
    im.save(os.path.join(OUT, "Fig01_workflow.png"), dpi=(300, 300))
    print("saved Fig01_workflow.png", im.size)

draw_workflow()

# ---------------- Figures 2-11 ----------------
compose("Fig02_QC_and_DEG.png", [
    ([("A", "QC_GSE4290_pca.png", 1), ("B", "GSE4290_volcano.png", 1)], 1000),
    ([("C", "GSE4290_heatmap.png", 1), ("D", "DEG_logFC_concordance.png", 1)], 1100),
])

compose("Fig03_WGCNA.png", [
    ([("A", "WGCNA_module_trait.png", 1), ("B", "WGCNA_dendrogram.png", 1)], 900),
    ([("C", "WGCNA_softthreshold.png", 1), ("D", "WGCNA_hub_top.png", 1)], 1000),
])

compose("Fig04_candidate_genes.png", [
    ([("A", "three_intersect_venn.png", 1), ("B", "robust_DEG_venn.png", 1)], 1000),
])

compose("Fig05_machine_learning.png", [
    ([("A", "ML_lasso_cv.png", 1), ("B", "ML_votes.png", 1)], 900),
    ([("C", "ML_importance.png", 1.35), ("D", "ML_bootstrap.png", 1)], 900),
])

compose("Fig06_prognostic_model.png", [
    ([("A", "Model_risk_triple.png", 1.15), ("B", "Model_KM_train.png", 1), ("C", "Model_ROC_train.png", 1)], 1150),
    ([("D", "Model_nomogram.png", 1)], 1100),
])

compose("Fig07_external_validation.png", [
    ([("A", "Val_forest.png", 1)], 900),
    ([("B", "Val_KM_CGGA325.png", 1), ("C", "Val_KM_CGGA693.png", 1)], 1050),
])

compose("Fig08_clinical_immune.png", [
    ([("A", "Clinical_forest.png", 1), ("B", "Clinical_subgroup_forest.png", 1)], 950),
    ([("C", "Immune_checkpoints.png", 1), ("D", "Immune_heatmap.png", 1)], 950),
])

compose("Fig09_single_cell.png", [
    ([("A", "scRNA_UMAP_celltype.png", 1), ("B", "scRNA_dotplot_core.png", 1)], 950),
    ([("C", "scRNA_malignant_core_vs_ferroptosis.png", 1)], 900),
])

compose("Fig10_drug_sensitivity.png", [
    ([("A", "Drug_high_sensitive.png", 1)], 1000),
    ([("B", "Drug_high_resistant.png", 1)], 1000),
    ([("C", "Drug_delta_bar.png", 1)], 900),
])

compose("Fig11_perturbation.png", [
    ([("A", "Perturb_markers.png", 1), ("B", "Perturb_core_heatmap.png", 1)], 950),
    ([("C", "Perturb_RSL3_core.png", 1), ("D", "Perturb_IFI16_axis.png", 1)], 950),
])
