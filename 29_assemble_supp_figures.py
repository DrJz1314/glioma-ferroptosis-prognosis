# 将补充面板矢量 PDF 拼成 Figure S1-S9（每张一个标题条 + A/B/C 面板），并合并为一份 PDF
# 布局原则：保持面板原始长宽比与自然尺寸；整张图统一缩放系数（同图字号一致）；宽度固定 960 pt。
from pathlib import Path
from pypdf import PdfReader, PdfWriter, PageObject, Transformation

VEC = Path("results/figures_vector")
OUT = Path("results/figures_supp_vector")
OUT.mkdir(parents=True, exist_ok=True)

W = 960.0
M = 18.0
G = 12.0
LBL = 20.0
ROW_GAP = 10.0
LABEL_SCALE = 0.60

labels = {L: PdfReader(str(VEC / "labels" / f"label_{L}.pdf")).pages[0] for L in "ABCDEFGHIJK"}

SUPPS = {
    "S1_QC_and_replication": ("S1", [
        ["QC_GSE4290_boxplot"],
        ["DEG_volcano_GSE147352", "DEG_volcano_GSE50161", "DEG_logFC_GSE50161"],
    ]),
    "S2_WGCNA_diagnostics": ("S2", [
        ["Supp_WGCNA_kME_GS_ferroptosis", "Supp_WGCNA_kME_GS_grade"],
        ["Supp_WGCNA_hub_counts"],
    ]),
    "S3_ML_diagnostics": ("S3", [
        ["Supp_ML_univariate_forest", "Supp_ML_HR_vs_bootstrap", "Supp_ML_algorithm_counts"],
    ]),
    "S4_Model_and_pathways": ("S4", [
        ["Model_calibration_12m", "Model_calibration_36m", "Model_calibration_60m"],
        ["Model_forest_train", "Benchmark_cindex"],
        ["Pathway_risk_lollipop", "Pathway_risk_scatter"],
    ]),
    "S5_External_and_clinical": ("S5", [
        ["Val_KM_GSE13041", "Val_KM_GSE83300", "Val_KM_GSE16011"],
        ["Cgga_risk_by_marker", "Tcga_risk_by_marker"],
        ["Cgga_subgroup_forest", "Tcga_subgroup_forest"],
        ["Tcga_molecular_forest", "DCA_ext"],
        ["Cal_ext_CGGA693"],
        ["Cal_ext_GSE16011"],
    ]),
    "S6_Immune_details": ("S6", [
        ["Immune_cor", "Supp_MCP_CGGA693_boxes"],
        ["Supp_immune_method_concordance"],
    ]),
    "S7_SingleCell": ("S7", [
        ["scRNA_UMAP_cluster", "scRNA_ferroptosis_umap", "scRNA_ferroptosis_violin"],
        ["Neftel_celltype_tsne", "Neftel_core_share", "Neftel_ferroptosis_by_celltype"],
    ]),
    "S8_CellChat": ("S8", [
        ["cellchat_signaling_role_scatter", "cellchat_top3_bubble"],
        ["cellchat_ferro_diff_network", "cellchat_ferro_net_heatmap"],
        ["cellchat_ferro_rankNet"],
    ]),
    "S9_Drug_target_and_perturbation": ("S9", [
        ["Perturb_RSL3_core", "Drug_target_enrichment_risk_up"],
        ["Drug_target_enrichment_candidates", "Drug_target_risk_alignment"],
    ]),
    "S10_DepMap_CPTAC_details": ("S10", [
        ["DepMap_glioma_gene_effect_violin", "CPTAC_protein_distribution"],
        ["CPTAC_risk_KM_risk_mRNA5", "CPTAC_risk_KM_risk_protein4"],
    ]),
}

def panel_page(key):
    p = VEC / (key + ".pdf")
    if not p.exists():
        p = Path("results/figures") / (key + ".pdf")
    return PdfReader(str(p)).pages[0]

def scale_size(p, s):
    return s * float(p.mediabox.width), s * float(p.mediabox.height)

def place(base, page, x, y, s):
    w, h = scale_size(page, s)
    t = Transformation().scale(s, s).translate(x, y)
    base.merge_transformed_page(page, t, over=True)
    return w, h

def compose(name, tag, rows):
    pages = [[(key, panel_page(key)) for key in row] for row in rows]
    row_nat_w = [sum(float(p.mediabox.width) for _, p in row) + G * (len(row) - 1) for row in pages]
    s = (W - 2 * M) / max(row_nat_w)
    row_h = [max(float(p.mediabox.height) for _, p in row) * s for row in pages]
    title_page = PdfReader(str(VEC / "titles" / f"{tag}_title.pdf")).pages[0]
    title_s = (W - 2 * M) / float(title_page.mediabox.width)
    _, title_h = scale_size(title_page, title_s)
    H = 2 * M + title_h + 4 + sum(LBL + h for h in row_h) + ROW_GAP * (len(rows) - 1) + 4
    base = PageObject.create_blank_page(width=W, height=H)
    y_top = H - M
    place(base, title_page, M, y_top - title_h, title_s)
    y_top -= title_h + 4
    letter_idx = 0
    for row, rh in zip(pages, row_h):
        rw = sum(float(p.mediabox.width) for _, p in row) * s + G * (len(row) - 1)
        x = (W - rw) / 2
        y_panel_top = y_top - LBL
        for key, p in row:
            w, h = scale_size(p, s)
            place(base, p, x, y_panel_top - h, s)
            lp = labels[chr(ord("A") + letter_idx)]
            lw, lh = scale_size(lp, LABEL_SCALE)
            place(base, lp, x, y_top - lh, LABEL_SCALE)
            letter_idx += 1
            x += w + G
        y_top = y_panel_top - rh - ROW_GAP
    wri = PdfWriter(); wri.add_page(base)
    out = OUT / f"Figure_{name}.pdf"
    with open(out, "wb") as f:
        wri.write(f)
    print(f"saved {out}  ({W:.0f} x {H:.0f} pt, scale={s:.3f}, ar={H/W:.2f})")
    return out

def main():
    files = []
    for name, (tag, rows) in SUPPS.items():
        files.append(compose(name, tag, rows))
    merged = PdfWriter()
    for f in files:
        merged.add_page(PdfReader(str(f)).pages[0])
    outm = OUT / "Supplementary_Figures_S1-S10_vector.pdf"
    with open(outm, "wb") as fh:
        merged.write(fh)
    print(f"merged saved -> {outm} ({len(merged.pages)} pages)")

if __name__ == "__main__":
    main()
