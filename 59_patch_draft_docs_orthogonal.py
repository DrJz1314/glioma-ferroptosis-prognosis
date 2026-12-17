from copy import deepcopy
from docx import Document
from docx.text.paragraph import Paragraph

def find(doc, start, contains=False):
    for p in doc.paragraphs:
        if (start in p.text) if contains else p.text.strip().startswith(start):
            return p
    raise RuntimeError(f"not found: {start}")

def clone_after(ref, template, text):
    el = deepcopy(template._p)
    p = Paragraph(el, ref._parent)
    for r in p.runs[1:]:
        r._element.getparent().remove(r._element)
    if p.runs:
        p.runs[0].text = text
    else:
        r = p.add_run(text)
        r.bold = False
        r.italic = False
    ref._p.addnext(el)
    return p

def set_text(p, text):
    if p.runs:
        for r in p.runs[1:]:
            r._element.getparent().remove(r._element)
        p.runs[0].text = text
    else:
        p.add_run(text)

# ---------------- Methods & Results draft ----------------
f = "论文Methods与Results草稿.docx"
d = Document(f)
head = find(d, "2.16 Audit")
idx = next(i for i, p in enumerate(d.paragraphs) if p._p is head._p)
body = d.paragraphs[idx + 1]
h17 = clone_after(body, head, "2.17 Orthogonal validation in dependency, proteomic and perturbation datasets")
b17 = clone_after(h17, body, (
    "CRISPR dependency data for diffuse glioma cell lines were obtained from the DepMap 24Q4 release (Chronos gene-effect scores). "
    "For each gene, the fraction of glioma lines with a gene effect below -0.5 was computed; GPX4, FTH1 and TFRC served as ferroptosis-pathway reference genes. "
    "CPTAC GBM proteomic, mRNA and clinical data were obtained from cBioPortal (study gbm_cptac_2021); protein abundance, log2 mRNA (FPKM-UQ + 1), clinical covariates and overall survival were analysed in up to 122 tumours. "
    "The six-gene mRNA score (same TCGA coefficients) and a four-protein proxy (KIF20A, TIMP1, CAPG and GLS2 protein abundances, standardized within the CPTAC cohort to zero mean and unit variance before applying the frozen TCGA coefficients; absolute risk was not compared across cohorts) were applied without refitting, and groups were compared by median split (log-rank test) and Cox regression per SD. "
    "mRNA-protein correlations were assessed by Spearman correlation. GSE236253 (RNA-seq of U87 cells treated with 10 uM erastin for 72 h versus control; n = 3 vs 3) was analysed with DESeq2 and compared with TCGA glioma-normal directions. "
    "These datasets assess dependency, protein-level concordance and acute perturbation response, respectively, and were not used for feature selection or model training."
))
body115 = find(d, "Core genes showed heterogeneous responses")
h39 = clone_after(body115, head, "3.9 Orthogonal validation in dependency, proteomic and perturbation datasets")
p391 = clone_after(h39, body, (
    "In DepMap 24Q4, among 72 diffuse glioma cell lines, KIF20A was a dependency (Chronos gene effect below -0.5) in 62.5% of lines, whereas STEAP3 and GLS2 were dependencies in 1.4% each and CAPG, TIMP1, GALNT14 and HOTAIR showed no dependency (Fig. 9A; Fig. S10A). "
    "Ferroptosis-pathway reference genes behaved as expected: GPX4 was a dependency in 88.9% of lines, FTH1 in 66.7% and TFRC in 26.4%, whereas ACSL4 (4.2%), SLC7A11, HMOX1, SLC40A1 and FTL were not dependencies (0%). "
    "Thus, the prognostic genes are not general essential dependencies of glioma cells; KIF20A is the only core gene with a consistent proliferation-related dependency."
))
p392 = clone_after(p391, body, (
    "In CPTAC GBM, mRNA-protein correlations were strong for KIF20A (Spearman rho = 0.62, n = 90), TIMP1 (0.84, n = 99), CAPG (0.83, n = 99), STEAP3 (0.80, n = 99) and GLS2 (0.62, n = 99), but weak for GALNT14 (0.18, n = 27; Fig. 9B; Fig. S10B). "
    "The six-gene mRNA risk score was associated with overall survival in 80 patients (HR per SD 1.37, 95% CI 1.07-1.77, P = 0.014; C-index 0.583; median-split log-rank P = 0.0043; adjusted for age and sex HR 1.47, 95% CI 1.09-1.97, P = 0.011; Fig. 9C). The five-gene score excluding HOTAIR was borderline (n = 96; HR 1.33, 95% CI 1.03-1.71, P = 0.028; median-split P = 0.059; Fig. S10C), whereas the four-protein proxy was not associated with survival (n = 87, HR 1.09, 95% CI 0.86-1.39, P = 0.48; median-split P = 0.36; Fig. S10D). "
    "Single-gene protein and mRNA associations were modest (Fig. 9F)."
))
p393 = clone_after(p392, body, (
    "In GSE236253 (U87 cells, erastin 10 uM for 72 h), 6,707 genes changed at FDR < 0.05 (3,288 up and 3,419 down), with induction of HMOX1 (log2FC +3.36), FTL (+1.97), FTH1 (+1.75), CHAC1 (+2.76), SLC7A11 (+3.66) and a small increase in GPX4 (+0.29), and a decrease in ACSL4 (-0.46; Fig. 9E). "
    "Among core genes, KIF20A (-4.35), STEAP3 (-1.13), CAPG (-0.32) and GLS2 (-1.24) decreased, whereas TIMP1 (+0.64) increased and HOTAIR (+2.09, FDR 0.32) was not significant (Fig. 9D,E). "
    "These responses place the core genes downstream of, or responsive to, acute ferroptosis stress rather than establishing them as causal drivers."
))
# Fig 9 and Fig S10 legends + S25-S27 descriptions
fig8 = next(p for p in d.paragraphs if p.text.strip().startswith("Fig. 8."))
clone_after(fig8, fig8, (
    "Fig. 9.  Orthogonal validation in dependency, proteomic and perturbation datasets. (A) DepMap CRISPR dependency in diffuse glioma lines: fraction of cell lines with a gene effect below -0.5 for core genes and ferroptosis-pathway genes. "
    "(B) CPTAC GBM mRNA-protein correlations for core genes. (C) Kaplan-Meier overall survival of CPTAC GBM patients stratified by the median of the six-gene mRNA risk score. "
    "(D) Log2 fold changes of core genes after erastin 10 uM for 72 h in U87 cells (GSE236253). (E) Volcano plot of GSE236253 differentially expressed genes; dashed lines indicate FDR and fold-change thresholds. "
    "(F) Single-gene survival associations for CPTAC mRNA and protein levels."
))
figS9 = find(d, "Fig. S9.")
clone_after(figS9, figS9, (
    "Fig. S10.  DepMap dependency and CPTAC proteomic details. (A) Distributions of DepMap CRISPR gene effect in diffuse glioma lines for core genes and ferroptosis-pathway genes; the dashed line marks -0.5. "
    "(B) CPTAC GBM protein abundance distributions for core genes and ferroptosis-pathway genes (log2 ratio). (C) Kaplan-Meier curves for the five-gene mRNA score excluding HOTAIR (n = 96). "
    "(D) Kaplan-Meier curves for the four-protein proxy (n = 87)."
))
s24 = find(d, "Table S24.")
for i, txt in [(25,
    "Table S25.  DepMap 24Q4 CRISPR dependency in diffuse glioma lines: core genes and ferroptosis-pathway genes, including dependency fractions and median gene effects."),
    (26, "Table S26.  CPTAC GBM orthogonal validation: mRNA-protein correlations, survival associations of mRNA and protein proxies, and per-patient risk scores."),
    (27, "Table S27.  GSE236253 erastin-treated U87 cells: core-gene and ferroptosis-marker differential expression results and pathway-level annotation.")]:
    s24 = clone_after(s24, s24, txt)
p157 = find(d, "Main panels are provided as vector PDFs")
set_text(p157, (
    "Main panels are provided as vector PDFs in results/figures_main_vector/ (Fig. 1–Fig. 9; merged file Main_Figures_1-9_vector.pdf), with 2400-px raster previews in results/figures_main/. "
    "Supplementary figures are provided as ten grouped vector PDFs (Fig. S1–S10) in results/figures_supp_vector/ (merged file Supplementary_Figures_S1-S10_vector.pdf); individual vector panels are in results/figures_vector/ and raster previews in results/figures/. "
    "Panel letters are already placed in the PDFs. Supplementary tables S1–S27 are integrated in Supplementary_Tables_S1-S27.xlsx (one description sheet plus one sheet per table; files from results/tables/ are stacked with section headers)."
))
p177 = find(d, "Main Tables 1–3 are provided below")
set_text(p177, p177.text.replace("S1–S24", "S1–S27"))
p209 = find(d, "Note. Supplementary Tables")
set_text(p209, (
    "Note. Supplementary Tables S1–S27 are compiled in Supplementary_Tables_S1-S27.xlsx with a Contents sheet and one worksheet per table; where a worksheet combines several CSV files, sections are separated by source-file headers."
))
d.save(f)

# ---------------- Introduction & Discussion draft ----------------
f2 = "论文Introduction与Discussion草稿.docx"
d2 = Document(f2)
last_p5 = find(d2, "Finally, CellChat analysis of GSE84465")
ph = clone_after(last_p5, find(d2, "Paragraph 5. Perturbation evidence"), "Paragraph 6. Orthogonal dependency, proteomic and perturbation validation")
pb = clone_after(ph, last_p5, (
    "Orthogonal validation added a dependency and proteomic dimension. In DepMap 24Q4, among 72 diffuse glioma cell lines, KIF20A was a dependency in 62.5% of lines, whereas STEAP3 and GLS2 were dependencies in 1.4% each and the remaining core genes were not dependencies; ferroptosis-pathway genes GPX4, FTH1 and TFRC were dependencies in 88.9%, 66.7% and 26.4% of lines, respectively. "
    "Thus, the core genes are not general essential genes of glioma cells, and KIF20A is the only core gene with a consistent proliferation-related dependency. "
    "In CPTAC GBM, mRNA and protein levels were strongly correlated for KIF20A, TIMP1, CAPG, STEAP3 and GLS2 but weakly for GALNT14. The six-gene mRNA score was associated with overall survival (n = 80; HR per SD 1.37, P = 0.014), whereas the four-protein proxy was not (n = 87; HR 1.09, P = 0.48), indicating that protein abundance alone does not reproduce the mRNA-based score. "
    "In GSE236253, erastin-treated U87 cells showed induction of canonical ferroptosis markers and a decrease in KIF20A, STEAP3, CAPG and GLS2, with an increase in TIMP1; these findings place the core genes downstream of or responsive to acute ferroptosis stress rather than establishing them as causal drivers. "
    "Together, these orthogonal data support KIF20A as a proliferation-related dependency and highlight the context dependence of the other core genes, but they also show that proteomic and perturbation evidence is partial and should not be over-interpreted."
))
set_text(find(d2, "Paragraph 6. Limitations"), "Paragraph 7. Limitations")
set_text(find(d2, "Paragraph 7. Conclusions"), "Paragraph 8. Conclusions")
p_sync = find(d2, "矢量主图在 results/figures_main_vector")
set_text(p_sync, p_sync.text.replace("Fig1_Discovery_and_DEG.pdf ～ Fig8_Drug_Perturbation.pdf", "Fig1_Discovery_and_DEG.pdf ～ Fig9_Orthogonal_validation.pdf").replace("Main_Figures_1-8_vector.pdf", "Main_Figures_1-9_vector.pdf").replace("Fig. S1–S9", "Fig. S1–S10").replace("S25–S27", "S25–S27"))
p_fig_sync = find(d2, "方法学图注、Results 中的图号引用")
set_text(p_fig_sync, p_fig_sync.text.replace("Fig 1–8", "Fig 1–9").replace("Fig. S1–S9", "Fig. S1–S10"))
d2.save(f2)
print("saved", f, f2)
