# 将补充面板矢量 PDF 拼成 Figure S1–S8（每张含矢量标题条 + A/B/C 面板），并合并为一份 PDF
from pathlib import Path
from pypdf import PdfReader, PdfWriter, PageObject, Transformation

VEC = Path("results/figures_vector")
OUT = Path("results/figures_supp_vector")
OUT.mkdir(parents=True, exist_ok=True)

W = 960.0
M = 24.0
G = 14.0
NCOL = 6
TITLE_H = 34.0
LBL = 22.0
ROW_GAP = 12.0
colw = (W - 2 * M - (NCOL - 1) * G) / NCOL

labels = {L: PdfReader(str(VEC / "labels" / f"label_{L}.pdf")).pages[0] for L in "ABCDEFGHIJK"}

SUPPS = {
    "S1_QC_and_replication": ("S1", [
        ([("QC_GSE4290_boxplot", 3), ("DEG_volcano_GSE147352", 3)], False),
        ([("DEG_volcano_GSE50161", 3), ("robust_DEG_venn", 3)], False),
        ([("DEG_logFC_GSE50161", 3)], True),
    ]),
    "S2_WGCNA_diagnostics": ("S2", [
        ([("Supp_WGCNA_kME_GS_ferroptosis", 3), ("Supp_WGCNA_kME_GS_grade", 3)], False),
        ([("Supp_WGCNA_hub_counts", 3)], True),
    ]),
    "S3_ML_diagnostics": ("S3", [
        ([("Supp_ML_univariate_forest", 3), ("Supp_ML_HR_vs_bootstrap", 3)], False),
        ([("Supp_ML_algorithm_counts", 3)], True),
    ]),
    "S4_Model_and_pathways": ("S4", [
        ([("Model_calibration_12m", 2), ("Model_calibration_36m", 2), ("Model_calibration_60m", 2)], False),
        ([("Model_forest_train", 3), ("Benchmark_cindex", 3)], False),
        ([("Pathway_risk_lollipop", 3), ("Pathway_risk_scatter", 3)], False),
    ]),
    "S5_External_and_clinical": ("S5", [
        ([("Val_KM_GSE13041", 3), ("Val_KM_GSE83300", 3)], False),
        ([("Cal_ext_CGGA693", 3), ("DCA_ext", 3)], False),
        ([("Cgga_risk_by_marker", 3), ("Tcga_risk_by_marker", 3)], False),
        ([("Cgga_subgroup_forest", 3), ("Tcga_subgroup_forest", 3)], False),
        ([("Tcga_molecular_forest", 3)], True),
    ]),
    "S6_Immune_details": ("S6", [
        ([("Immune_cor", 3), ("Supp_MCP_CGGA693_boxes", 3)], False),
        ([("Supp_immune_method_concordance", 3)], True),
    ]),
    "S7_SingleCell_communication": ("S7", [
        ([("scRNA_UMAP_cluster", 3), ("scRNA_ferroptosis_umap", 3)], False),
        ([("scRNA_ferroptosis_violin", 3), ("Neftel_celltype_tsne", 3)], False),
        ([("Neftel_core_share", 3), ("Neftel_ferroptosis_by_celltype", 3)], False),
        ([("cellchat_signaling_role_scatter", 3), ("cellchat_top3_bubble", 3)], False),
        ([("cellchat_ferro_diff_network", 3), ("cellchat_ferro_net_heatmap", 3)], False),
        ([("cellchat_ferro_rankNet", 3)], True),
    ]),
    "S8_Drug_target_and_perturbation": ("S8", [
        ([("Perturb_RSL3_core", 3), ("Drug_target_enrichment_risk_up", 3)], False),
        ([("Drug_target_enrichment_candidates", 3), ("Drug_target_risk_alignment", 3)], False),
    ]),
}

def panel_page(key):
    return PdfReader(str(VEC / (key + ".pdf"))).pages[0]

def place(base, page, x, y, w):
    pw = float(page.mediabox.width); ph = float(page.mediabox.height)
    s = w / pw
    h = ph * s
    t = Transformation().scale(s, s).translate(x, y)
    base.merge_transformed_page(page, t, over=True)
    return w, h

def place_h(base, page, x, y, h):
    # 按固定高度缩放（用于标题条）
    pw = float(page.mediabox.width); ph = float(page.mediabox.height)
    s = h / ph
    w = pw * s
    t = Transformation().scale(s, s).translate(x, y)
    base.merge_transformed_page(page, t, over=True)
    return w, h

def compose(name, tag, rows):
    row_info = []
    letter_idx = 0
    for items, center in rows:
        total_span = sum(sp for _, sp in items)
        content_w = total_span * colw + (total_span - len(items)) * G
        x0 = (W - content_w) / 2 if (center and total_span < NCOL) else M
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
    H = 2 * M + TITLE_H + sum(LBL + mh for _, mh in row_info) + ROW_GAP * (len(row_info) - 1) + 6
    base = PageObject.create_blank_page(width=W, height=H)
    # 标题条（矢量文字）
    title_page = PdfReader(str(VEC / "titles" / f"{tag}_title.pdf")).pages[0]
    y_top = H - M
    # 标题条缩放到内容宽度
    tw, th = place_h(base, title_page, M, y_top - TITLE_H, TITLE_H)
    # 标题条可能比 W 窄/宽，这里按高度缩放（宽度 13.33in = 960pt，比例刚好合适）
    y_top -= TITLE_H + 4
    for row, maxh in row_info:
        y_panel_top = y_top - LBL
        y_panel_bottom = y_panel_top - maxh
        for key, p, x, w, h, letter in row:
            place(base, p, x, y_panel_top - h, w)
            lp = labels[letter]
            lw = 0.80 * float(lp.mediabox.width)
            place(base, lp, x, y_top - lw - 1, lw)
        y_top = y_panel_bottom - ROW_GAP
    wri = PdfWriter(); wri.add_page(base)
    out = OUT / f"Figure_{name}.pdf"
    with open(out, "wb") as f:
        wri.write(f)
    print(f"saved {out}  ({W:.0f} x {H:.0f} pt)")
    return out

def main():
    files = []
    for name, (tag, rows) in SUPPS.items():
        files.append(compose(name, tag, rows))
    merged = PdfWriter()
    for f in files:
        merged.add_page(PdfReader(str(f)).pages[0])
    outm = OUT / "Supplementary_Figures_S1-S8_vector.pdf"
    with open(outm, "wb") as fh:
        merged.write(fh)
    print(f"merged saved -> {outm} ({len(merged.pages)} pages)")

if __name__ == "__main__":
    main()
