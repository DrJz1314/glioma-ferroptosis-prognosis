from docx import Document
from copy import deepcopy
import re, sys

def replace_text(doc, old, new, required=False):
    hit = 0
    for p in doc.paragraphs:
        if old in p.text:
            if len(p.runs) == 1:
                p.runs[0].text = p.runs[0].text.replace(old, new)
            else:
                txt = p.text.replace(old, new)
                for r in p.runs: r.text = ""
                p.runs[0].text = txt
            hit += 1
    for t in doc.tables:
        for row in t.rows:
            for cell in row.cells:
                for p in cell.paragraphs:
                    if old in p.text:
                        if len(p.runs) == 1:
                            p.runs[0].text = p.runs[0].text.replace(old, new)
                        else:
                            txt = p.text.replace(old, new)
                            for r in p.runs: r.text = ""
                            p.runs[0].text = txt
                        hit += 1
    if required and hit == 0:
        print("MISS:", old[:60])
    return hit

def append_after(doc, needle, add):
    for p in doc.paragraphs:
        if needle in p.text:
            if p.runs:
                r = p.add_run(add)
            else:
                p.text = p.text + add
            return True
    return False

for fn in ['论文完整投稿稿.docx','论文Methods与Results草稿.docx','论文Introduction与Discussion草稿.docx']:
    d = Document(fn)
    # global corrections
    replace_text(d, '13,362 genes', '23,520 genes')
    replace_text(d, 'intercept-only recalibration of the cohort baseline hazard', 'cohort-specific baseline-hazard recalibration with fixed coefficients')
    replace_text(d, 'intercept-only Cox recalibration', 'cohort-specific baseline-hazard recalibration with fixed coefficients')
    replace_text(d, 'The score compared favourably with published', 'The score performed similarly to published')
    replace_text(d, 'seven ferroptosis-related core genes', 'seven ferroptosis-associated candidate genes')
    replace_text(d, 'and 0.445 excluding; rho 0.246 in GSE131928, excluding core genes and 0.285 including', 'and 0.445 excluding; rho 0.246 in GSE131928 excluding the core genes and 0.285 including them')
    # Main manuscript specific
    if fn == '论文完整投稿稿.docx':
        # Abstract Results: use improved paragraph (includes pseudobulk + proliferation comparator)
        for p in d.paragraphs:
            if p.text.startswith('Results: From 1,626 high-confidence'):
                new = ("Results: From 1,626 high-confidence differentially expressed genes, 221 WGCNA hub genes and 564 FerrDb genes, 41 candidates yielded seven candidate genes; backward selection produced a six-gene score (KIF20A, CAPG, TIMP1, GLS2, HOTAIR and GALNT14). In TCGA, the score predicted overall survival (C-index 0.857; 12-, 36- and 60-month AUCs 0.899, 0.936 and 0.873; bootstrap optimism-corrected C-index 0.854) and remained independently associated with survival after adjustment for clinical and molecular variables, although discrimination was limited within GBM (C-index 0.614 in the TCGA GBM subgroup and 0.548 in GSE13041). Across five external cohorts, C-index values were 0.753 and 0.717 in CGGA, 0.709 in GSE16011, 0.628 in GSE83300 and 0.548 in GSE13041; observed-to-expected ratios approached unity at 36–60 months after cohort-level baseline-hazard recalibration, whereas the original training baseline underestimated early mortality in platform-distinct cohorts. Nested cross-validation of the reduced selection pipeline gave mean outer-fold C-index values of 0.848 (5-fold × 10 repeats) and 0.850 (10-fold × 10 repeats). In TCGA, the score had a higher C-index than a composite proliferation score (0.857 vs 0.703) or MKI67 expression (0.681), remained associated with survival after mutual adjustment (HR per SD 4.81, 95% CI 3.93–5.89), and the proliferation score did not (HR 0.98, 95% CI 0.84–1.15); the difference in discrimination was smaller in CGGA693 (0.717 vs 0.665 for proliferation and 0.648 for MKI67). Single-cell analysis demonstrated heterogeneous cell-of-origin: HOTAIR and KIF20A were predominantly malignant-cell derived, whereas CAPG and TIMP1 were mainly myeloid/stromal; a higher core-gene score in malignant cells correlated modestly with ferroptosis activity (Spearman rho = 0.486 including the core genes and 0.445 excluding them in GSE84465; 0.246 excluding and 0.285 including them in GSE131928), but the patient-level pseudobulk correlation in GSE131928 was not significant (rho = 0.263, P = 0.185, 27 patients). RSL3 and erastin induced canonical ferroptosis markers, but core genes responded heterogeneously; KIF20A was downregulated in both settings. DepMap identified KIF20A as the only consistent CRISPR dependency among the core genes (62.5% of diffuse glioma lines), while CPTAC showed strong mRNA–protein correlations for five of six core genes with quantified protein and an association of the six-gene mRNA score with survival (HR per SD 1.37, P = 0.014), whereas a four-protein surrogate did not validate (HR 1.09, P = 0.48). CellChat found no convincing ligand–receptor role for the core genes; the GLS2 annotation reflects an intracellular glutaminase rather than a secreted ligand.")
                for r in p.runs: r.text = ''
                p.runs[0].text = new
                break
        # Methods 2.16 append proliferation comparator and pseudobulk
        append_after(d, 'As a proliferation comparator,', '') if False else None
        for p in d.paragraphs:
            if p.text.startswith('Four internal audits were performed.'):
                r = p.add_run(' As a proliferation comparator, a composite score was computed as the mean z-score of the four Hallmark proliferation gene sets (E2F targets, G2M checkpoint, MYC targets V1 and V2) and MKI67 expression was assessed separately; both were compared with the risk score by C-index and in mutually adjusted Cox models in TCGA and CGGA693.')
                break
        for p in d.paragraphs:
            if p.text.startswith('The GSE84465 dataset'):
                # find end of Methods single-cell paragraph: append before "Lineage assignment" impossible with simple append; append at end
                r = p.add_run(' Patient-level pseudobulk was computed for GSE131928 by averaging malignant-cell core and ferroptosis scores within each patient, restricted to patients with at least 20 malignant cells (27 patients), and tested with Spearman correlation.')
                break
        # Results 3.7 append pseudobulk sentence
        append_after(d, 'The within-malignant-cell core–ferroptosis association was replicated in direction but was weaker (rho = 0.246).',
                     ' Including the seven core genes in the ferroptosis score gave rho = 0.285. At the patient level, pseudobulk analysis of 27 patients with at least 20 malignant cells showed a consistent but non-significant correlation (rho = 0.263, P = 0.185).')
        # Results 3.4 append proliferation comparator paragraph before 3.5
        # locate paragraph starting 3.5 and insert before it
        for i,p in enumerate(d.paragraphs):
            if p.text.startswith('3.5 External validation'):
                newp = d.add_paragraph('Proliferation is a major determinant of survival in glioma and may explain part of the score’s performance. We therefore compared the risk score with a composite proliferation score (mean z-score of Hallmark E2F_TARGETS, G2M_CHECKPOINT, MYC_TARGETS_V1 and MYC_TARGETS_V2) and with MKI67 expression. In TCGA, the risk score achieved a C-index of 0.857, compared with 0.703 for the proliferation score and 0.681 for MKI67. The risk score was correlated with the proliferation score (Spearman rho = 0.525) but remained associated with survival after mutual adjustment (HR per SD 4.81, 95% CI 3.93–5.89), whereas the proliferation score did not (HR 0.98, 95% CI 0.84–1.15, P = 0.85). In CGGA693, the corresponding C-index values were 0.717, 0.665 and 0.648; both the risk score (HR per SD 1.77, 95% CI 1.53–2.06) and the proliferation score (HR 1.29, 95% CI 1.11–1.50, P = 8.3 × 10⁻⁴) were independently associated with survival after mutual adjustment. Thus the score captures information beyond proliferation, although the two are correlated and the margin is smaller in CGGA693.')
                p._p.addprevious(newp._p)
                break
    if fn == '论文Methods与Results草稿.docx':
        for p in d.paragraphs:
            if p.text.startswith('Four internal audits were performed.'):
                p.add_run(' As a proliferation comparator, a composite score was computed as the mean z-score of the four Hallmark proliferation gene sets (E2F targets, G2M checkpoint, MYC targets V1 and V2) and MKI67 expression was assessed separately; both were compared with the risk score by C-index and in mutually adjusted Cox models in TCGA and CGGA693.')
                break
        for p in d.paragraphs:
            if p.text.startswith('The GSE84465 dataset'):
                p.add_run(' Patient-level pseudobulk was computed for GSE131928 by averaging malignant-cell core and ferroptosis scores within each patient, restricted to patients with at least 20 malignant cells (27 patients), and tested with Spearman correlation.')
                break
        append_after(d, 'The within-malignant-cell core–ferroptosis association was replicated in direction but was weaker (rho = 0.246).',
                     ' Including the seven core genes in the ferroptosis score gave rho = 0.285. At the patient level, pseudobulk analysis of 27 patients with at least 20 malignant cells showed a consistent but non-significant correlation (rho = 0.263, P = 0.185).')
        for i,p in enumerate(d.paragraphs):
            if p.text.startswith('3.5 External validation'):
                newp = d.add_paragraph('Proliferation is a major determinant of survival in glioma and may explain part of the score’s performance. We therefore compared the risk score with a composite proliferation score (mean z-score of Hallmark E2F_TARGETS, G2M_CHECKPOINT, MYC_TARGETS_V1 and MYC_TARGETS_V2) and with MKI67 expression. In TCGA, the risk score achieved a C-index of 0.857, compared with 0.703 for the proliferation score and 0.681 for MKI67. The risk score was correlated with the proliferation score (Spearman rho = 0.525) but remained associated with survival after mutual adjustment (HR per SD 4.81, 95% CI 3.93–5.89), whereas the proliferation score did not (HR 0.98, 95% CI 0.84–1.15, P = 0.85). In CGGA693, the corresponding C-index values were 0.717, 0.665 and 0.648; both the risk score (HR per SD 1.77, 95% CI 1.53–2.06) and the proliferation score (HR 1.29, 95% CI 1.11–1.50, P = 8.3 × 10⁻⁴) were independently associated with survival after mutual adjustment. Thus the score captures information beyond proliferation, although the two are correlated and the margin is smaller in CGGA693.')
                p._p.addprevious(newp._p)
                break
    if fn == '论文Introduction与Discussion草稿.docx':
        replace_text(d, 'intercept-only recalibration of the cohort baseline hazard', 'cohort-specific baseline-hazard recalibration with fixed coefficients')
        replace_text(d, 'The score compared favourably with published', 'The score performed similarly to published')
        # append pseudobulk to single-cell discussion
        append_after(d, 'The within-malignant-cell core–ferroptosis association was replicated in direction but was weaker (rho = 0.246).',
                     ' Including the seven core genes in the ferroptosis score gave rho = 0.285. At the patient level, pseudobulk analysis of 27 patients with at least 20 malignant cells showed a consistent but non-significant correlation (rho = 0.263, P = 0.185).')
        # append comparator sentence to model performance paragraph
        append_after(d, 'These findings place the score in the category of a modest additional marker',
                     ' A formal proliferation comparator showed that the score had a higher C-index than a composite Hallmark proliferation score in TCGA (0.857 vs 0.703) and CGGA693 (0.717 vs 0.665) and remained independently associated with survival after mutual adjustment in both cohorts, although the margin was smaller in CGGA693.')
    d.save(fn)
    print('saved', fn)
