from docx import Document
from docx.text.paragraph import Paragraph
from copy import deepcopy

path = '论文完整投稿稿.docx'
d = Document(path)
P = d.paragraphs

def clone_with_text(template, text):
    el = deepcopy(template._p)
    p = Paragraph(el, template._parent)
    for r in p.runs[1:]:
        r._element.getparent().remove(r._element)
    if p.runs:
        p.runs[0].text = text
    else:
        p.add_run(text)
    return p

def find(prefix):
    for p in d.paragraphs:
        if p.text.strip().startswith(prefix):
            return p
    raise KeyError(prefix)

def insert_before(ref, template, text):
    new = clone_with_text(template, text)
    ref._p.addprevious(new._p)
    return new

def insert_after(ref, template, text):
    new = clone_with_text(template, text)
    ref._p.addnext(new._p)
    return new

# Title
P[0].runs[0].text = 'Identification of ferroptosis-related core genes and a prognostic risk model for glioma: a multi-cohort, single-cell, proteomic and perturbation analysis'

# Abstract Methods / Results / Conclusions
p = find('Methods:')
p.runs[1].text = ('We integrated TCGA-LGG/GBM (n = 658), two CGGA cohorts (n = 222 and 404 evaluable), six GEO cohorts (GSE4290, GSE147352, GSE50161, GSE13041, GSE83300 and GSE16011), the FerrDb v2 gene set (564 genes), two single-cell datasets (GSE84465 and GSE131928), three perturbation/radiotherapy-resistance datasets (GSE243848, GSE273549 and GSE274090), GDSC2, CellChatDB, DepMap 24Q4 CRISPR dependency data, CPTAC GBM proteomics and GSE236253 erastin-treated U87 RNA-seq. Differential expression, gene co-expression network analysis (WGCNA), three machine-learning algorithms (LASSO, random survival forest and XGBoost) with univariate Cox screening and bootstrap stability selection, Cox modelling, external validation, calibration, molecular adjustment, immune deconvolution, single-cell analysis, drug-sensitivity prediction and cell-cell communication inference were performed. Four internal audits were added: circularity-sensitivity analysis, nested cross-validation (5-fold and 10-fold outer loops), 1,000-bootstrap optimism estimation and benchmarking against published ferroptosis-related signatures; orthogonal validation used DepMap, CPTAC and erastin perturbation data.')
p = find('Results:')
p.runs[1].text = ('We identified 1,626 high-confidence differentially expressed genes, 221 WGCNA hub genes and 41 ferroptosis-related candidates, from which seven core genes (KIF20A, TIMP1, CAPG, HOTAIR, STEAP3, GALNT14 and GLS2) were selected; backward selection produced a six-gene prognostic score (KIF20A, CAPG, TIMP1, GLS2, HOTAIR and GALNT14). The score predicted overall survival in TCGA (C-index 0.857; 12/36/60-month AUC 0.899/0.936/0.873) and in two independent Chinese cohorts (C-index 0.753 and 0.717), remained independently associated with survival after adjustment for clinical and molecular variables, but showed limited discrimination within GBM (C-index 0.614 in TCGA GBM; 0.548 in GSE13041; 0.628 in GSE83300; 0.709 in GSE16011; sensitivity including one zero-time GSE16011 event 0.707). Nested cross-validation gave mean outer-fold C-indices of 0.848 (5-fold x 10 repeats) and 0.850 (10-fold x 10 repeats). Calibration of the original training baseline was poor in platform-distinct cohorts (slopes 0.21-0.43) and improved after cohort-level intercept recalibration; the model performed comparably to or better than published ferroptosis signatures in TCGA and CGGA693. Single-cell analysis revealed heterogeneous cell-of-origin (HOTAIR and KIF20A predominantly malignant; CAPG predominantly myeloid; TIMP1 and STEAP3 context-dependent), and inferCNV supported the marker-defined malignant annotation (AUC 0.900); while a higher core-gene score was associated with higher ferroptosis activity within malignant cells (rho = 0.445 after excluding the core genes in GSE84465, 0.486 including them; rho = 0.246 in GSE131928). Perturbation responses were heterogeneous: KIF20A was down-regulated by RSL3, CAPG responded in opposite directions under different stressors, and HOTAIR, TIMP1 and GALNT14 showed weak responses. High-risk tumours showed myeloid/stromal enrichment and higher immune-checkpoint expression; immune T-cell signals were method-dependent. Predicted drug sensitivity differed for 160 of 198 drugs; temozolomide showed no difference as a negative control. CellChat annotated only GLS2 in a significant ligand-receptor complex, but GLS2 is an intracellular enzyme rather than a secreted ligand, so none of the core genes was a credible ligand-receptor participant. In orthogonal validation, KIF20A was the only core gene with a substantial CRISPR dependency in diffuse glioma lines (62.5% vs <=1.4% for the others); core-gene mRNA and protein levels were strongly correlated in CPTAC GBM, and the six-gene mRNA score remained associated with survival (n = 80; HR per SD 1.37, P = 0.014), whereas a four-protein proxy did not validate. In U87 cells, erastin strongly reduced KIF20A and altered STEAP3, CAPG and GLS2, with a canonical ferroptosis transcriptional response.')
p = find('Conclusions:')
p.runs[1].text = ('This multi-cohort study defines a pan-glioma, predominantly LGG-oriented ferroptosis-related prognostic stratification tool that adds modest information beyond clinical and molecular variables. The component genes are biologically heterogeneous, and their cell origin and stress responses are context-dependent. Orthogonal dependency, proteomic and perturbation analyses provide partial support, mainly for KIF20A as a proliferation-associated dependency and stress-responsive gene, but also show that the other core genes are not general essential dependencies and that protein-level validation is incomplete. The model should be used as a hypothesis-generating stratification tool rather than a GBM-specific or causal biomarker; functional validation of CAPG and STEAP3 and prospective validation remain necessary.')

# Methods 2.17 before Results
res_head = find('3. Results')
body_t = find('3.1 Discovery cohort')
sec_t = find('2.16 Audit and sensitivity analyses')
m_head = insert_before(res_head, sec_t, '2.17 Orthogonal validation in dependency, proteomic and perturbation datasets')
m1 = insert_before(res_head, body_t, 'CRISPR dependency data for diffuse glioma cell lines were obtained from the DepMap 24Q4 release (Chronos gene-effect scores). For each gene, the fraction of glioma lines with a gene effect below -0.5 was computed; GPX4, FTH1 and TFRC served as ferroptosis-pathway reference genes. CPTAC GBM proteomic, mRNA and clinical data were obtained from cBioPortal (study gbm_cptac_2021). Protein abundance, log2 mRNA (FPKM-UQ + 1), clinical covariates and overall survival were analysed in up to 122 tumours; the six-gene mRNA score (same TCGA coefficients) and a four-protein proxy (KIF20A, TIMP1, CAPG and GLS2 protein abundances standardized within the CPTAC cohort to zero mean and unit variance before applying the frozen TCGA coefficients; absolute risk was not compared across cohorts) were applied without refitting, and groups were compared by median split (log-rank test) and Cox regression per SD. mRNA-protein correlations were assessed by Spearman correlation. GSE236253 (RNA-seq of U87 cells treated with 10 uM erastin for 72 h versus control; n = 3 vs 3) was analysed with DESeq2 and compared with TCGA glioma-normal directions. These analyses were treated as orthogonal, hypothesis-generating validation and were not used for model selection.')
m2 = insert_before(res_head, body_t, 'CellChat ligand-receptor interactions were interpreted only as inferred communication because an intracellular enzyme (GLS2) can be annotated as a ligand-receptor participant in the absence of a secreted ligand; GLS2 was therefore not considered a credible communication node. All statistical tests were two-sided; Benjamini-Hochberg correction was applied where indicated, and a P value below 0.05 was considered nominally significant.')

# Results 3.9 before Discussion
disc = find('4. Discussion')
rsec = find('3.8 Drug sensitivity, drug-target enrichment and perturbation validation')
r_head = insert_before(disc, rsec, '3.9 Orthogonal validation in dependency, proteomic and perturbation datasets')
r1 = insert_before(disc, body_t, 'In DepMap 24Q4, among 72 diffuse glioma cell lines, KIF20A was a dependency (Chronos gene effect below -0.5) in 62.5% of lines, whereas STEAP3 and GLS2 were dependencies in 1.4% each and CAPG, TIMP1, GALNT14 and HOTAIR showed no dependency (Fig. 9A; Fig. S10A). Ferroptosis-pathway reference genes behaved as expected: GPX4 was a dependency in 88.9% of lines, FTH1 in 66.7% and TFRC in 26.4%, whereas ACSL4 (4.2%), SLC7A11, HMOX1, SLC40A1 and FTL were not dependencies (0%). Thus, the prognostic genes are not general essential dependencies of glioma cells; KIF20A is the only core gene with a consistent proliferation-related dependency.')
r2 = insert_before(disc, body_t, 'In CPTAC GBM, mRNA-protein correlations were strong for KIF20A (Spearman rho = 0.62, n = 90), TIMP1 (0.84, n = 99), CAPG (0.83, n = 99), STEAP3 (0.80, n = 99) and GLS2 (0.62, n = 99), but weak for GALNT14 (0.18, n = 27; Fig. 9B; Fig. S10B). The six-gene mRNA risk score was associated with overall survival in 80 patients (HR per SD 1.37, 95% CI 1.07-1.77, P = 0.014; C-index 0.583; median-split log-rank P = 0.0043; adjusted for age and sex HR 1.47, 95% CI 1.09-1.97, P = 0.011; Fig. 9C). The five-gene score excluding HOTAIR was borderline (n = 96, HR 1.33, 95% CI 1.03-1.71, P = 0.028; median-split P = 0.059; Fig. S10C), whereas the four-protein proxy was not associated with survival (n = 87, HR 1.09, 95% CI 0.86-1.39, P = 0.48; median-split P = 0.36; Fig. S10D). Single-gene protein and mRNA associations were modest (Fig. 9F).')
r3 = insert_before(disc, body_t, 'In GSE236253 (U87 cells, erastin 10 uM for 72 h), 6,707 genes changed at FDR < 0.05 (3,288 up and 3,419 down), with induction of HMOX1 (log2FC +3.36), FTL (+1.97), FTH1 (+1.75), CHAC1 (+2.76), SLC7A11 (+3.66) and a small increase in GPX4 (+0.29), and a decrease in ACSL4 (-0.46) (Fig. 9E). Among core genes, KIF20A (-4.35), STEAP3 (-1.13), CAPG (-0.32) and GLS2 (-1.24) decreased, whereas TIMP1 (+0.64) increased and HOTAIR (+2.09; FDR 0.32) was not significant (Fig. 9D,E). These responses place the core genes downstream of, or responsive to, acute ferroptosis stress rather than establishing them as causal drivers.')

# Discussion paragraph before limitations
lim = find('This study has several limitations')
d1 = insert_before(lim, body_t, 'Orthogonal analyses added an independent layer of evidence but also clarified its limits. In DepMap, only KIF20A showed a consistent CRISPR dependency among the seven core genes, with about 63% of diffuse glioma lines below the gene-effect threshold, while the other genes were not dependencies; this supports a proliferation-associated role for KIF20A rather than a shared essential function of the signature. In CPTAC GBM, core-gene mRNA and protein levels were strongly correlated for five of six genes, and the six-gene mRNA score retained a modest association with overall survival (HR per SD 1.37, P = 0.014), although the four-protein proxy did not validate, indicating incomplete translation of the signature to the protein level. In U87 cells, erastin induced a canonical ferroptosis response and down-regulated KIF20A, STEAP3 and GLS2, whereas CAPG and TIMP1 behaved differently; these findings are consistent with context-dependent stress responses rather than a single direction of regulation. Together, the orthogonal data support the biological relevance of KIF20A and parts of the signature but do not establish causality or clinical utility.')

# Figure legends
fig8 = find('Fig. 8.')
fig9_text = ('Fig. 9.  Orthogonal validation in dependency, proteomic and perturbation datasets. (A) DepMap CRISPR dependency in diffuse glioma lines: fraction of cell lines with a gene effect below -0.5 for core and ferroptosis-pathway genes. (B) CPTAC GBM mRNA-protein correlations for core genes. (C) Kaplan-Meier overall survival of CPTAC GBM patients stratified by the median of the six-gene mRNA risk score. (D) Log2 fold changes of core genes after erastin 10 uM for 72 h in U87 cells (GSE236253). (E) Volcano plot of GSE236253 differentially expressed genes; dashed lines indicate FDR and fold-change thresholds. (F) Single-gene survival associations for CPTAC mRNA and protein levels.')
insert_after(fig8, fig8, fig9_text)
s9 = find('Fig. S9.')
s10_text = ('Fig. S10.  DepMap dependency and CPTAC proteomic details. (A) DepMap gene-effect distributions in diffuse glioma lines for core genes and ferroptosis-pathway genes. (B) CPTAC GBM protein abundance distributions for core and ferroptosis-pathway genes. (C) Kaplan-Meier curves for the five-gene mRNA risk score (excluding HOTAIR) in CPTAC GBM. (D) Kaplan-Meier curves for the four-protein proxy in CPTAC GBM.')
insert_after(s9, s9, s10_text)

# Supplementary table legends S25-27
s24 = find('Table S24.')
s25 = insert_after(s24, s24, 'Table S25.  DepMap 24Q4 CRISPR dependency in diffuse glioma lines: core genes and ferroptosis-pathway genes, including dependency fractions and median gene effects.')
s26 = insert_after(s25, s24, 'Table S26.  CPTAC GBM orthogonal validation: mRNA-protein correlations, survival association of mRNA and protein proxies, and clinical covariates.')
s27 = insert_after(s26, s24, 'Table S27.  GSE236253 erastin-treated U87 cells: core-gene and ferroptosis-marker differential expression results and pathway-level concordance.')
# update note
for p in d.paragraphs:
    if p.text.startswith('Note. Supplementary Tables S1'):
        p.runs[0].text = 'Note. Supplementary Tables S1-S27 are compiled in Supplementary_Tables_S1-S27.xlsx (Contents sheet plus one worksheet per table; Table S1 includes data sources and file provenance; Tables S2-S27 contain the audit and orthogonal-validation analyses).'
        break
# Availability
p = find('All datasets analysed')
p.runs[0].text = ('All datasets analysed in this study are publicly available through TCGA (https://www.cancer.gov/tcga), CGGA (http://www.cgga.org.cn/), GEO (GSE4290, GSE147352, GSE50161, GSE13041, GSE83300, GSE16011, GSE84465, GSE131928, GSE243848, GSE273549, GSE274090 and GSE236253), UCSC Xena (https://xena.ucsc.edu/), cBioPortal (https://www.cbioportal.org/, including CPTAC GBM), DepMap (https://depmap.org/), FerrDb (http://www.zhounan.org/ferrdb/), GDSC2, MSigDB, DGIdb, Enrichr and CellChatDB. R/Python analysis scripts are available at https://github.com/DrJz1314/glioma-ferroptosis-prognosis; a canonical numbers manifest is provided at results/tables/numbers_manifest.csv.')
d.save(path)
print('saved', path)
