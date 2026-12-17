# ============================================================
# 27_compose_vector_figures.py
# 将 results/figures_vector/ 中的矢量面板按 8 个 Results 拼版为矢量 PDF。
# 布局原则：保持每个面板的原始长宽比与自然尺寸；同一张图内所有面板使用同一个缩放系数，
# 确保字号一致；整图宽度统一为 960 pt，高度按内容自适应。
# ============================================================
from pypdf import PdfReader, PdfWriter, PageObject, Transformation
from pathlib import Path

VEC = Path("results/figures_vector")
OUT = Path("results/figures_main_vector")
OUT.mkdir(parents=True, exist_ok=True)

W = 960.0
M = 18.0
G = 12.0
LBL = 22.0
ROW_GAP = 10.0
LABEL_SCALE = 0.65

FIGS = {
    "Fig1_Discovery_and_DEG": [
        ["Fig01A_workflow"],
        ["QC_GSE4290_pca", "robust_DEG_venn"],
        ["GSE4290_heatmap", "GSE4290_volcano", "DEG_logFC_concordance"],
        ["enrich_GO_BP_dot", "enrich_KEGG_dot"],
    ],
    "Fig2_WGCNA": [
        ["WGCNA_module_trait", "WGCNA_dendrogram"],
        ["WGCNA_softthreshold", "WGCNA_hub_top"],
    ],
    "Fig3_Candidate_ML": [
        ["three_intersect_venn", "ML_lasso_cv"],
        ["ML_importance", "ML_bootstrap"],
        ["ML_votes"],
    ],
    "Fig4_Prognostic_model": [
        ["Model_risk_triple", "Model_KM_train"],
        ["Model_ROC_train", "PH_sensitivity"],
        ["Model_calibration_36m"],
    ],
    "Fig5_External_validation": [
        ["Val_forest", "Val_KM_CGGA325"],
        ["Val_KM_CGGA693", "Clinical_forest"],
        ["Clinical_subgroup_forest", "Cgga_molecular_forest"],
        ["Cal_ext_CGGA325"],
    ],
    "Fig6_Immune_microenvironment": [
        ["Immune_checkpoints", "Immune_boxes"],
        ["Immune_heatmap", "Immune_mcpcounter_boxes"],
        ["Immune_xcell_boxes"],
    ],
    "Fig7_SingleCell_Communication": [
        ["scRNA_UMAP_celltype", "scRNA_dotplot_core", "scRNA_malignant_core_vs_ferroptosis"],
        ["Neftel_dotplot_core", "Neftel_malignant_core_vs_ferroptosis", "scRNA_CNV_burden"],
        ["cellchat_pathway_infoflow", "cellchat_ferro_pathway_diff"],
    ],
    "Fig8_Drug_Perturbation": [
        ["Drug_delta_bar", "Drug_high_sensitive"],
        ["Drug_high_resistant", "Perturb_IFI16_axis"],
        ["Perturb_markers", "Perturb_core_heatmap"],
    ],
    "Fig9_Orthogonal_validation": [
        ["DepMap_glioma_dependency", "CPTAC_core_protein_mRNA_correlation"],
        ["CPTAC_risk_KM_risk_mRNA6", "GSE236253_core_genes_logFC", "GSE236253_volcano"],
        ["CPTAC_core_survival_forest"],
    ],
}

labels = {L: PdfReader(str(VEC / "labels" / f"label_{L}.pdf")).pages[0] for L in "ABCDEFGH"}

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

def compose(name, rows):
    pages = [[(key, panel_page(key)) for key in row] for row in rows]
    row_nat_w = [sum(float(p.mediabox.width) for _, p in row) + G * (len(row) - 1) for row in pages]
    s = (W - 2 * M) / max(row_nat_w)
    row_h = [max(float(p.mediabox.height) for _, p in row) * s for row in pages]
    H = 2 * M + sum(LBL + h for h in row_h) + ROW_GAP * (len(rows) - 1) + 4
    base = PageObject.create_blank_page(width=W, height=H)
    y_top = H - M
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
    out = OUT / f"{name}.pdf"
    with open(out, "wb") as f:
        wri.write(f)
    print(f"saved {out}  ({W:.0f} x {H:.0f} pt, scale={s:.3f}, ar={H/W:.2f})")

def main():
    for name, rows in FIGS.items():
        compose(name, rows)
    merged = PdfWriter()
    for name in FIGS:
        merged.add_page(PdfReader(str(OUT / f"{name}.pdf")).pages[0])
    outm = OUT / "Main_Figures_1-9_vector.pdf"
    with open(outm, "wb") as f:
        merged.write(f)
    print("merged saved ->", outm)

if __name__ == "__main__":
    main()
