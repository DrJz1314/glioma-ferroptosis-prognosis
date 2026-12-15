# ============================================================
# 27_compose_vector_figures.py
# 将 results/figures_vector/ 中的矢量面板按 8 个 Results 拼版为矢量 PDF
# 输出：results/figures_main_vector/Fig1_...pdf ~ Fig8_...pdf
#       以及 Main_Figures_1-8_vector.pdf（合并预览版）
# ============================================================
from pypdf import PdfReader, PdfWriter, PageObject, Transformation
from pathlib import Path

VEC = Path("results/figures_vector")
OUT = Path("results/figures_main_vector")
OUT.mkdir(parents=True, exist_ok=True)

W = 960.0
M = 24.0
G = 14.0
NCOL = 6
LBL = 26.0
ROW_GAP = 14.0
colw = (W - 2 * M - (NCOL - 1) * G) / NCOL

# each row: (list of (panel_name, span), center_row?)
FIGS = {
    "Fig1_Discovery_and_DEG": [
        ([("Fig01A_workflow", 6)], True),
        ([("QC_GSE4290_pca", 2), ("GSE4290_volcano", 2), ("GSE4290_heatmap", 2)], False),
        ([("DEG_logFC_concordance", 2), ("enrich_GO_BP_dot", 2), ("enrich_KEGG_dot", 2)], False),
    ],
    "Fig2_WGCNA": [
        ([("WGCNA_module_trait", 3), ("WGCNA_dendrogram", 3)], False),
        ([("WGCNA_softthreshold", 3), ("WGCNA_hub_top", 3)], False),
    ],
    "Fig3_Candidate_ML": [
        ([("three_intersect_venn", 3), ("ML_lasso_cv", 3)], False),
        ([("ML_votes", 3), ("ML_importance", 3)], False),
        ([("ML_bootstrap", 3)], True),
    ],
    "Fig4_Prognostic_model": [
        ([("Model_risk_triple", 3), ("Model_KM_train", 3)], False),
        ([("Model_ROC_train", 3), ("Model_nomogram", 3)], False),
        ([("Model_calibration_36m", 3), ("PH_sensitivity", 3)], False),
    ],
    "Fig5_External_validation": [
        ([("Val_forest", 3), ("Val_KM_CGGA325", 3)], False),
        ([("Val_KM_CGGA693", 3), ("Clinical_forest", 3)], False),
        ([("Clinical_subgroup_forest", 3), ("Cgga_molecular_forest", 3)], False),
        ([("Cal_ext_CGGA325", 6)], False),
    ],
    "Fig6_Immune_microenvironment": [
        ([("Immune_checkpoints", 3), ("Immune_boxes", 3)], False),
        ([("Immune_heatmap", 2), ("Immune_mcpcounter_boxes", 4)], False),
        ([("Immune_xcell_boxes", 4)], True),
    ],
    "Fig7_SingleCell_Communication": [
        ([("scRNA_UMAP_celltype", 3), ("scRNA_dotplot_core", 3)], False),
        ([("scRNA_malignant_core_vs_ferroptosis", 2), ("Neftel_dotplot_core", 2),
          ("Neftel_malignant_core_vs_ferroptosis", 2)], False),
        ([("cellchat_pathway_infoflow", 3), ("cellchat_ferro_pathway_diff", 3)], False),
    ],
    "Fig8_Drug_Perturbation": [
        ([("Drug_delta_bar", 2), ("Drug_high_sensitive", 4)], False),
        ([("Drug_high_resistant", 4)], True),
        ([("Perturb_markers", 3), ("Perturb_core_heatmap", 3)], False),
        ([("Perturb_IFI16_axis", 3)], True),
    ],
}

labels = {}
for L in "ABCDEFGH":
    labels[L] = PdfReader(str(VEC / "labels" / f"label_{L}.pdf")).pages[0]

def panel_page(key):
    return PdfReader(str(VEC / (key + ".pdf"))).pages[0]

def place(base, page, x, y, w):
    pw = float(page.mediabox.width); ph = float(page.mediabox.height)
    s = w / pw
    h = ph * s
    t = Transformation().scale(s, s).translate(x, y)
    base.merge_transformed_page(page, t, over=True)
    return s * pw, h

def compose(name, rows):
    # pre-read and compute row sizes
    row_info = []
    letter_idx = 0
    for items, center in rows:
        total_span = sum(sp for _, sp in items)
        # geometry
        content_w = total_span * colw + (total_span - len(items)) * G
        if center and total_span < NCOL:
            x0 = (W - content_w) / 2 + G / 2  # compensate gutter? fixed below
        else:
            x0 = M
        row = []
        maxh = 0
        x = x0
        for key, sp in items:
            w = sp * colw + (sp - 1) * G
            p = panel_page(key)
            pw = float(p.mediabox.width); ph = float(p.mediabox.height)
            h = w * ph / pw
            letter = chr(ord("A") + letter_idx)
            letter_idx += 1
            row.append((key, p, x, w, h, letter))
            maxh = max(maxh, h)
            x += w + G
        row_info.append((row, maxh))
    H = 2 * M + sum(LBL + mh for _, mh in row_info) + ROW_GAP * (len(row_info) - 1) + 8
    base = PageObject.create_blank_page(width=W, height=H)
    y_top = H - M
    for row, maxh in row_info:
        y_panel_top = y_top - LBL
        y_panel_bottom = y_panel_top - maxh
        for key, p, x, w, h, letter in row:
            # top align panels within row
            place(base, p, x, y_panel_top - h, w)
            lp = labels[letter]
            lw = 0.80 * float(lp.mediabox.width)
            place(base, lp, x, y_top - lw - 1, lw)
        y_top = y_panel_bottom - ROW_GAP
    wri = PdfWriter(); wri.add_page(base)
    out = OUT / f"{name}.pdf"
    with open(out, "wb") as f:
        wri.write(f)
    print(f"saved {out}  ({W:.0f} x {H:.0f} pt)")

for name, rows in FIGS.items():
    compose(name, rows)

# merged preview
merged = PdfWriter()
for name in FIGS:
    r = PdfReader(str(OUT / f"{name}.pdf"))
    merged.add_page(r.pages[0])
with open(OUT / "Main_Figures_1-8_vector.pdf", "wb") as f:
    merged.write(f)
print("merged saved")
