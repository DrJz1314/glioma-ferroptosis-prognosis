from docx import Document
import re

REPL = [
 ("In the 157 GSE4290 tumor samples, WGCNA", "In the 153 GSE4290 glioma samples, WGCNA"),
 ("WGCNA [14] was performed on the 157 tumor samples of GSE4290", "WGCNA [14] was performed on the 153 GSE4290 glioma samples"),
 ("WGCNA was performed on the 157 tumour samples of GSE4290", "WGCNA was performed on the 153 GSE4290 glioma samples"),
 ("In the 157 GSE4290 tumour samples, WGCNA", "In the 153 GSE4290 glioma samples, WGCNA"),
 ("In GSE147352 (GBM vs normal brain)", "In GSE147352 (GBM and LGG vs normal brain)"),
 ("In GSE147352 (GBM versus normal brain)", "In GSE147352 (GBM and LGG versus normal brain)"),
 ("converged on seven core ferroptosis-related candidate genes", "identified seven ferroptosis-associated candidate genes"),
 ("We identified seven ferroptosis-related core genes", "We identified seven ferroptosis-associated candidate genes"),
 ("we identified seven ferroptosis-related core genes", "we identified seven ferroptosis-associated candidate genes"),
 ("seven core ferroptosis-related candidate genes", "seven ferroptosis-associated candidate genes"),
 ("complete selection pipeline", "reduced selection pipeline"),
 ("entire candidate-selection and modelling pipeline", "reduced candidate-selection and modelling pipeline"),
 ("refitted the complete selection pipeline", "were used to estimate optimism for the fixed six-gene model"),
 ("Model-level optimism and stability: 1,000 bootstrap resamples refitted the complete selection pipeline", "Model-level optimism and stability: 1,000 bootstrap resamples were used to estimate optimism for the fixed six-gene model (genes fixed; coefficients re-estimated)"),
 ("The apparent C-index was corrected for optimism with 1,000 bootstrap resamples in which genes, coefficients and cut-point were refitted on the bootstrap sample and evaluated on the original sample (model-level optimism correction)", "The apparent C-index of the fixed six-gene model was corrected for optimism with 1,000 bootstrap resamples in which coefficients were re-estimated on each bootstrap sample and evaluated on the original sample"),
 ("calibration slopes ranged from 0.21 to 0.74, indicating cohort- and platform-dependent calibration", "observed-to-expected ratios approached unity at 36–60 months after cohort-level baseline-hazard recalibration, whereas the original training baseline underestimated early mortality in platform-distinct cohorts"),
 ("and calibration slopes were below 1 (0.73 and 0.59), indicating moderate shrinkage of the training effect", "and the Cox coefficients of the cohort-standardized risk score were 0.73 and 0.59 (ln HR per SD)"),
 ("(calibration slopes 0.21-0.43)", "(Cox coefficients of the cohort-standardized risk score 0.21-0.43 ln HR per SD)"),
 ("(slopes 0.21–0.43;", "(Cox coefficients 0.21–0.43 ln HR per SD;"),
 ("calibration slopes 0.21-0.43", "Cox coefficients of the cohort-standardized risk score 0.21-0.43 ln HR per SD"),
 ("calibration slopes 0.21–0.43", "Cox coefficients of the cohort-standardized risk score 0.21–0.43 ln HR per SD"),
 ("with calibration slopes of 0.74 (CGGA325) and 0.59 (CGGA693)", "with Cox coefficients of the cohort-standardized risk score of 0.74 (CGGA325) and 0.59 (CGGA693; ln HR per SD)"),
 ("intercept-only recalibration of the baseline hazard", "cohort-specific baseline-hazard recalibration"),
 ("intercept-only Cox recalibration", "cohort-specific baseline-hazard recalibration"),
 ("calibration slopes at 12, 36 and 60 months", "Cox coefficients of the cohort-standardized risk score (ln HR per SD) at 12, 36 and 60 months"),
 ("observed-to-expected (O/E) ratios and calibration slopes at 12, 36 and 60 months", "observed-to-expected (O/E) ratios and Cox coefficients of the cohort-standardized risk score at 12, 36 and 60 months"),
 ("Calibration slope estimates relate observed outcomes to the predicted linear predictor and were not treated as a measure of discrimination.", "The Cox coefficient of the cohort-standardized risk score estimates the association between the linear predictor and observed outcomes within each cohort and was not treated as a measure of discrimination."),
 ("(rho 0.486 in GSE84465 and 0.246 in GSE131928, including core genes)", "(rho 0.486 in GSE84465, including core genes and 0.445 excluding; rho 0.246 in GSE131928, excluding core genes and 0.285 including)"),
 ("(Spearman rho = 0.246, P = 1.9e-95; Wilcoxon P = 1.6e-52)", "(Spearman rho = 0.246, P = 1.9e-95; 0.285 including core genes; Wilcoxon P = 1.6e-52)"),
 ("spatial transcriptomics and multi-omic profiling have shown that glioblastoma cellular states are spatially organised and plastic [15,16]", "single-cell and multi-omic profiling have shown that glioblastoma cellular states are organized and plastic [6,15,35]"),
 ("compared favourably with published ferroptosis signatures", "performed similarly to published ferroptosis signatures"),
 ("The score compared favourably with published ferroptosis signatures", "The score performed similarly to published ferroptosis signatures"),
 ("Fig. 3D", "Fig. 3D"),
 ("LASSO selection frequency across 100 bootstrap resamples; dashed line indicates the 0.6 threshold", "LASSO selection frequency across 100 subsampling iterations (80% of patients, without replacement); dashed line indicates the 0.6 threshold"),
 ("LASSO selection frequency across 100 bootstrap resamples", "LASSO selection frequency across 100 subsampling iterations (80% of patients, without replacement)"),
 ("Thirteen genes had a bootstrap selection frequency of at least 0.6 across 100 resamples", "Thirteen genes had a selection frequency of at least 0.6 across 100 subsampling iterations (80% of patients, without replacement)"),
 ("Stability was assessed separately by 100 bootstrap resamples (80% of patients each)", "Stability was assessed separately by 100 subsampling iterations (80% of patients per iteration, without replacement)"),
 ("Table 2. External validation of the six-gene risk score in five independent cohorts.", "Table 2. External validation of the prognostic risk score in five independent cohorts."),
 ("A five-gene score (HOTAIR unavailable in CGGA, GPL96 and GPL8542) was applied using frozen training coefficients, scaling parameters and cutoff without refitting.", "A five-gene score (HOTAIR unavailable in CGGA, GPL96 and GPL8542) was applied using frozen training coefficients and cutoff; expression values were standardized within each cohort (cohort-specific mean and SD) for the primary analysis, and training-set standardization was evaluated as a sensitivity analysis without refitting."),
 ("Table S14. External calibration (original and recalibrated baseline hazard; O/E, calibration slope) and IPCW decision-curve metrics.", "Table S14. External calibration (original and cohort-specific baseline hazard; O/E ratios, Cox coefficients of the cohort-standardized risk score and IPCW decision-curve metrics)."),
 ("Table S5. Bootstrap selection frequencies and three-algorithm votes.", "Table S5. Selection frequencies (100 subsampling iterations, 80% of patients, without replacement) and three-algorithm votes (univariate Cox was a pre-screen and was not counted among the three selection algorithms)."),
 ("Table S24. Nested cross-validation of the selection and modelling pipeline (5-fold × 10 repeats and 10-fold × 10-repeat sensitivity analysis).", "Table S24. Nested cross-validation of the reduced selection and modelling pipeline (univariate Cox screening, LASSO-Cox and multivariable Cox; 5-fold × 10 repeats and 10-fold × 10-repeat sensitivity analysis)."),
 ("KIF20A, TIMP1, CAPG, GALNT14, HOTAIR and ACADSB were selected in 100% of outer folds, GLS2 in 98% and STEAP3 in 72%.", "KIF20A, TIMP1, CAPG, GALNT14, HOTAIR and ACADSB were selected in 100% of outer folds, GLS2 in 98% and STEAP3 in 72%. ACADSB was selected by only two of the four methods (univariate Cox and LASSO-Cox; n_methods = 2) and therefore did not meet the prespecified rule; high nested stability and selection by the primary voting rule address different questions."),
 ("Among the 41 candidates, 34 were associated with overall survival in univariate Cox regression", "Among the 41 candidates, 34 were associated with overall survival in univariate Cox regression"),
]

def replace_in_para(p, old, new):
    if old not in p.text:
        return False
    if len(p.runs) == 0:
        p.add_run(p.text.replace(old, new))
    else:
        txt = p.text.replace(old, new)
        # keep first run formatting for all paragraphs edited here; later global formatting standardizes
        p.runs[0].text = txt
        for r in p.runs[1:]:
            r.text = ""
    return True

def patch_doc(fn):
    d = Document(fn)
    count = 0
    for old, new in REPL:
        if old == new: continue
        for p in d.paragraphs:
            if replace_in_para(p, old, new): count += 1
        for t in d.tables:
            for row in t.rows:
                for cell in row.cells:
                    for p in cell.paragraphs:
                        if replace_in_para(p, old, new): count += 1
    d.save(fn)
    print(fn, "replacements:", count)

# additional explicit paragraph edits: ACADSB anchored after nested-CV sentence in Results 3.4 (done via replacement above),
# and replace Results 3.4 "complete selection" phrase
for f in ["论文完整投稿稿.docx", "论文Methods与Results草稿.docx", "论文Introduction与Discussion草稿.docx"]:
    patch_doc(f)
