# 把 results/tables 下的全部 CSV 整合进一个 Excel 工作簿：说明 sheet + Table S1–S27（每表一个 sheet，多文件分段）
import os, math
from pathlib import Path
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.cell.cell import Cell

ROOT = Path(".")
TDIR = ROOT / "results" / "tables"
OUT = ROOT / "Supplementary_Tables_S1-S27.xlsx"

TABLES = [
    ("S1_QC_probe_annotation", "Table S1", "Data sources, sample composition, quality control and probe annotation metrics for each dataset",
     ["GSE4290_probe2gene.csv", "numbers_manifest.csv", "numbers_consistency_report.csv"], "Data sources and figure provenance (Sections A and B), GSE4290 probe-to-gene annotation (Section C), the canonical numbers manifest and its consistency-check report."),
    ("S2_Differential_expression", "Table S2", "Full differential expression results of GSE4290, GSE147352 and GSE50161",
     ["GSE4290_DEG.csv", "GSE4290_DEG_sig.csv", "GSE147352_DEG.csv", "GSE147352_DEG_LGGvsNormal.csv",
      "GSE147352_DEG_sig.csv", "GSE50161_DEG.csv", "GSE50161_replication_check.csv",
      "robust_DEG.csv", "robust_DEG_both.csv", "robust_DEG_relaxed.csv", "high_confidence_DEG.csv",
      "TCGA_risk_DEG.csv", "enrich_GO_BP.csv", "enrich_KEGG.csv"],
     "Full/complete and significant DEG results, cross-cohort robust DEGs (two/three cohorts), GO-BP and KEGG enrichment, and TCGA high- vs low-risk DEGs."),
    ("S3_WGCNA_modules_hubs", "Table S3", "WGCNA module annotation (color + GO-BP program), assignment, trait correlations, GO enrichment and 221 hub genes",
     ["WGCNA_module_annotation.csv", "WGCNA_module_GO_BP.csv", "WGCNA_module_assignment.csv", "WGCNA_module_genes.csv", "WGCNA_module_trait.csv", "WGCNA_hub_genes.csv"],
     "Module annotation by color plus enriched biological program; GO-BP enrichment of module genes; module assignment of 5,000 variable genes; module-gene kME/GS; module-trait correlations; 221 hub genes."),
    ("S4_ML_selection_details", "Table S4", "Machine-learning selection details and proliferation comparator: univariate Cox, LASSO, RF and XGBoost results",
     ["candidate_genes.csv", "core_candidates.csv", "core_genes.csv", "ml_univariate_cox.csv",
      "ml_rsf_importance.csv", "ml_xgb_importance.csv", "proliferation_comparator.csv"],
     "41 candidate genes, 7 mechanistic candidates from the three-way intersection, final 7 modelling genes, univariate Cox and RF/XGBoost importance, and direct comparison with a composite Hallmark proliferation score and MKI67."),
    ("S5_Bootstrap_votes", "Table S5", "Bootstrap selection frequencies and three-algorithm votes",
     ["ml_bootstrap_freq.csv", "ml_votes.csv"], "Bootstrap selection frequencies (100 resamples) and three-algorithm vote matrix (LASSO, random survival forest, XGBoost; univariate Cox shown as screening only)."),
    ("S6_Clinical_independence", "Table S6", "Multivariable Cox model of clinical independence",
     ["clinical_independence.csv", "model_coefficients.csv", "model_frozen_parameters.csv", "subgroup_HR.csv", "subgroup_interaction_tests.csv",
      "validation_groups.csv", "validation_summary.csv", "validation_normalization_sensitivity.csv", "validation_GSE16011_zero_sensitivity.csv", "model_metrics.csv", "immune_purity_xcell_sensitivity.csv", "model_cutoffs.csv", "validation_GSE16011_LGG.csv", "validation_GSE16011_by_grade.csv"], "Multivariable Cox models, subgroup HRs and interaction tests, validation groups/summary, GSE16011 zero-time sensitivity, model metrics, strict-normalization sensitivity analyses and immune-purity sensitivity analyses."),
    ("S7_Single_cell_annotation", "Table S7", "Single-cell marker sets, cluster annotation and core-gene lineage shares (GSE84465)",
     ["scRNA_celltype_summary.csv", "scRNA_core_by_celltype.csv", "scRNA_core_share_by_celltype.csv",
      "scRNA_core_detection_by_celltype.csv", "scRNA_cnv_scores.csv", "scRNA_cnv_validation_summary.csv", "scRNA_cnv_by_celltype.csv", "scRNA_cnv_core_validation.csv", "scRNA_ferroptosis_noncore_sensitivity.csv"],
     "GSE84465 cell-type summary, core-gene expression and detection fractions by cell type, and inferCNV CNV-burden validation."),
    ("S8_Immune_ssGSEA_checkpoints", "Table S8", "Immune infiltration (ssGSEA) and checkpoint comparisons",
     ["immune_diff.csv", "immune_diff_adjusted.csv", "immune_checkpoints.csv", "immune_scores.csv"],
     "13 immune/stromal ssGSEA group differences (raw and adjusted), checkpoint gene differences and per-sample ssGSEA scores."),
    ("S9_Calibration_DCA", "Table S9", "Calibration, Schoenfeld and decision curve metrics",
     ["external_calibration_summary.csv", "external_DCA_36m.csv", "GSE16011_clinical_analysis.csv", "GSE16011_survival_summary.csv"], "External calibration O/E, Cox coefficient (ln HR per SD) and 36-month IPCW decision-curve net benefit."),
    ("S10_Drug_sensitivity", "Table S10", "Predicted IC50 and group differences for all 198 drugs",
     ["drug_risk_diff.csv", "drug_IC50_predicted.csv"], "Risk-group difference summary for 198 drugs and predicted IC50 matrix (658 TCGA samples × 198 drugs)."),
    ("S11_Perturbation", "Table S11", "Core-gene responses in perturbation and radiotherapy-resistance datasets",
     ["perturb_core_consistency.csv", "perturb_RSL3_contrasts.csv", "perturb_radioresistant.csv", "perturb_shIFI16.csv"],
     "Core-gene perturbation consistency score across five contrasts, full-genome RSL3 contrasts, radioresistance and shIFI16 contrasts."),
    ("S12_PH_sensitivity", "Table S12", "Proportional-hazards sensitivity analyses: piecewise HR, time-dependent HR, RMST, landmark and stratified Cox models",
     ["ph_sensitivity.csv"], "Summary of piecewise Cox, time-dependent HR, RMST, landmark and stratified Cox sensitivity analyses."),
    ("S13_Molecular_markers", "Table S13", "Molecular-marker associations and adjusted Cox models in CGGA (IDH, 1p/19q, MGMT) and TCGA (IDH, 1p/19q)",
     ["cgga_molecular_association.csv", "cgga_molecular_cox.csv", "cgga_molecular_subgroups.csv",
      "tcga_molecular_association.csv", "tcga_molecular_cox.csv", "tcga_molecular_grade_medians.csv",
      "tcga_molecular_group_dist.csv", "tcga_molecular_subgroups.csv"],
     "CGGA and TCGA IDH/1p19q/MGMT/grade associations, sequential adjusted Cox models and subgroup analyses."),
    ("S14_External_calibration", "Table S14", "External calibration (O/E, Cox coefficient [ln HR per SD]) and IPCW decision-curve metrics across external cohorts",
     ["external_calibration_summary.csv", "external_DCA_36m.csv", "GSE16011_clinical_analysis.csv", "GSE16011_survival_summary.csv"], "CGGA325/CGGA693 external calibration and decision curves (same source files as S9)."),
    ("S15_Pathway_risk", "Table S15", "Hallmark pathway-risk score Spearman correlations in TCGA and CGGA693 (50 pathways)",
     ["pathway_risk_correlation.csv", "pathway_risk_correlation_wide.csv"], "Spearman correlations between 50 Hallmark pathways and the risk score in TCGA and CGGA693 (long and wide format)."),
    ("S16_Immune_deconvolution", "Table S16", "MCP-counter and xCell immune/stromal scores by risk group and their ssGSEA concordance",
     ["immune_mcpcounter_tcga.csv", "immune_mcpcounter_cgga693.csv", "immune_mcpcounter_cgga693_with_risk.csv",
      "immune_mcpcounter_diff.csv", "immune_xcell_tcga.csv", "immune_xcell_diff.csv", "immune_method_concordance.csv"],
     "MCP-counter/xCell per-sample scores, group differences and directional concordance among three algorithms."),
    ("S17_Incremental_benchmark", "Table S17", "Incremental C-index and likelihood-ratio tests for the risk score and comparison with FerrDb mean z-score",
     ["benchmark_incremental.csv", "benchmark_ferrdb_score.csv", "bootstrap_optimism_summary.csv"], "Incremental C-index/LRT and comparison of the risk score versus FerrDb mean z-score."),
    ("S18_Neftel_validation", "Table S18", "Independent single-cell validation in GSE131928: core-gene expression by cell class, malignant-cell correlation and patient-level pseudobulk correlation",
     ["neftel_core_by_celltype.csv", "neftel_core_share_by_celltype.csv", "neftel_ferroptosis_by_celltype.csv",
      "neftel_malignant_correlation.csv", "GSE131928_patient_pseudobulk.csv", "GSE131928_patient_pseudobulk_summary.csv"], "Neftel cell-class expression/origin shares, ferroptosis scores, malignant-cell correlation and patient-level pseudobulk sensitivity analysis."),
    ("S19_Drug_target_enrichment", "Table S19", "Drug-target enrichment (DGIdb direct interactions; Enrichr DGIdb/DSigDB for risk-group DEGs and candidate genes) and target-expression direction of predicted candidate drugs",
     ["dgidb_core_interactions.csv", "dgidb_candidate_interactions.csv", "dgidb_drug_alias_map.csv",
      "dgidb_predicted_drug_targets.csv", "enrichr_drugtargets.csv", "enrichr_drugtargets_top.csv",
      "drug_target_risk_alignment.csv", "drug_target_risk_alignment_merged.csv",
      "drug_target_risk_alignment_targets.csv", "drug_target_risk_alignment_targets_merged.csv"],
     "DGIdb direct interactions, Enrichr enrichment, candidate drug target-expression alignment and alias merging."),
    ("S20_CellChat_GSE84465", "Table S20", "CellChat cell–cell communication summary in GSE84465: significant ligand–receptor pairs, pathways and core-gene participation",
     ["cellchat_LR_pairs.csv", "cellchat_summary.csv", "cellchat_pathway_infoflow.csv", "cellchat_net_count.csv",
      "cellchat_net_weight.csv", "cellchat_core_gene_pairs.csv", "cellchat_core_gene_agg.csv"],
     "All-cell CellChat significant LR pairs, pathway information flow, network interaction counts/weights and core-gene participation."),
    ("S21_CellChat_ferroptosis", "Table S21", "High- versus low-ferroptosis cell communication comparison after balanced stratified sampling",
     ["cellchat_ferro_group_summary.csv", "cellchat_ferro_group_pathway.csv", "cellchat_ferro_group_LRdiff.csv"],
     "HighFerr vs LowFerr group summaries, pathway differences and LR pair differences after balanced stratified sampling."),
    ("S22_Signature_benchmark", "Table S22", "Benchmark against published ferroptosis-related prognostic signatures in TCGA and CGGA cohorts",
     ["audit_signature_benchmark.csv"],
     "C-index, time-dependent AUC and HR per SD of the present model versus published signatures (Chen 2021, Zheng 2021, Yun 2022)."),
    ("S23_WGCNA_circularity", "Table S23", "WGCNA circularity-sensitivity analysis after removing the core or candidate genes from the ferroptosis score",
     ["audit_wgcna_module_trait.csv", "audit_wgcna_hub_overlap.csv", "audit_wgcna_candidate_gs.csv"],
     "Module-trait correlations, hub-gene overlap and candidate-gene gene significance under the original, core-removed and candidate-removed scores."),
    ("S24_Nested_CV", "Table S24", "Nested cross-validation of the selection and modelling pipeline (5-fold × 10 repeats; 10-fold × 10-repeat sensitivity analysis)",
     ["audit_nested_cv_summary.csv", "audit_nested_cv_folds.csv", "audit_nested_cv_selection_freq.csv", "audit_nested_cv_10fold_summary.csv", "audit_nested_cv_10fold_folds.csv"],
     "Outer-fold performance summaries for both schemes, outer-fold results and feature-selection frequencies."),
    ("S25_DepMap_dependency", "Table S25", "DepMap 24Q4 CRISPR dependency in diffuse glioma lines: core genes and ferroptosis-pathway genes",
     ["depmap_core_dependency_summary.csv", "depmap_diffuse_glioma_gene_effect.csv", "depmap_core_codependency_top20.csv", "depmap_core_codependency_top25.csv"],
     "CRISPR dependency fractions, median gene effects, per-line gene effects and co-dependency results in diffuse glioma lines."),
    ("S26_CPTAC_validation", "Table S26", "CPTAC GBM orthogonal validation: mRNA-protein correlations and survival associations",
     ["cptac_genes_protein_mrna_correlation.csv", "cptac_genes_survival_univariable.csv", "cptac_risk_score_validation.csv", "cptac_risk_scores.csv"],
     "CPTAC GBM mRNA-protein correlations, single-gene survival associations, risk-score validation and per-patient scores."),
    ("S27_GSE236253_erastin", "Table S27", "GSE236253 erastin-treated U87 cells: core-gene and ferroptosis-marker differential expression results",
     ["GSE236253_U87_erastin_core_genes.csv", "GSE236253_U87_erastin_ferroptosis_markers.csv", "GSE236253_U87_erastin_DESeq2.csv"],
     "DESeq2 results for core genes, ferroptosis markers and the full transcriptome after erastin 10 μM for 72 h."),
]

DATA_SOURCES = [
    # Dataset, Accession, Source/portal, Platform, Sample composition, Role in analysis, Figures/tables, Notes
    ("TCGA-LGG/GBM", "TCGA", "UCSC Xena (HiSeqV2) and clinical data", "RNA-seq (Illumina HiSeq, RSEM)",
     "658 patients (147 GBM, 511 LGG; 238 deaths) after exclusion of 4 without survival, 3 with non-positive follow-up and 5 with prior glioma",
     "Training cohort; clinical/molecular and immune analyses",
     "Tables 1, 3, S6, S10, S12, S13, S14, S16, S17; Figs. 4, 6A-E, 8A-C",
     "Expression log2(RSEM + 1); primary tumors only. IDH/1p19q status from PanCancer Atlas 2018 SUBTYPE calls; MGMT unavailable."),
    ("CGGA mRNAseq_325", "CGGA", "http://www.cgga.org.cn/", "RNA-seq (RSEM)",
     "325 patients; 222 evaluable with OS and vital status (138 deaths)",
     "External validation; molecular-marker adjustment", "Tables 2, 3, S13, S14, S15; Figs. 5B, 5D-F, S5D,F,J",
     "HOTAIR unavailable; five-gene score applied with frozen parameters."),
    ("CGGA mRNAseq_693", "CGGA", "http://www.cgga.org.cn/", "RNA-seq (RSEM)",
     "693 patients; 404 evaluable with OS and vital status (209 deaths)",
     "External validation; molecular-marker adjustment; pathway replication", "Tables 2, 3, S13, S14, S15; Figs. 5C, 5D-G, S5D,F,H,I,J",
     "HOTAIR unavailable; five-gene score applied with frozen parameters."),
    ("GSE4290", "GSE4290", "GEO (GPL570)", "Affymetrix HG-U133 Plus 2.0 microarray",
     "180 samples: 153 gliomas (77 GBM, 45 WHO II, 31 WHO III) and 23 non-tumor brains; 4 samples without histological diagnosis excluded",
     "Discovery cohort; differential expression; WGCNA", "Tables S1, S2, S3; Figs. 1B-E,G,H, 2, 3A",
     "Microarray signal log2-transformed; probes collapsed to 23,520 genes by highest mean expression."),
    ("GSE147352", "GSE147352", "GEO (GPL20301)", "RNA-seq",
     "118 samples: 85 GBM, 18 LGG and 15 normal brain", "Independent discovery replication", "Table S2; Figs. 1C,F, S1B",
     "Submitter-provided DESeq2-normalised counts; log2(x + 1)."),
    ("GSE50161", "GSE50161", "GEO (GPL570)", "Affymetrix HG-U133 Plus 2.0 microarray",
     "130 samples: 34 GBM, 13 normal brain, 15 pilocytic astrocytoma, 46 ependymoma and 22 medulloblastoma",
     "Replication cohort", "Table S2; Figs. S1C,D",
     "Only 34 GBM and 13 normal samples retained for replication; 98.3% direction concordance with GSE4290."),
    ("GSE13041", "GSE13041", "GEO (GPL96)", "Affymetrix HG-U133A microarray",
     "191 evaluable patients (176 deaths); GPL96 used (largest available platform subset)", "External validation",
     "Table 2; Figs. 5A, S5A", "Primarily GBM; median follow-up 12.8 months; HOTAIR unavailable."),
    ("GSE83300", "GSE83300", "GEO (GPL6480)", "Agilent microarray", "50 evaluable GBM (39 deaths)",
     "External validation", "Table 2; Figs. 5A, S5B", "Small sample size; OS in months from characteristics."),
    ("GSE16011", "GSE16011", "GEO (GPL8542)", "Affymetrix HG-U133 Plus 2.0 microarray",
     "284 samples (276 gliomas and 8 normal); 271 with positive OS (238 deaths) in primary validation; 272/239 including 406 at 0.12 months", "External validation (five-gene score); GSE16011 LGG subgroup",
     "Tables 2, S6, S9; Figs. 5A, S5C,K", "OS not in GEO metadata; extracted from Gravendeel 2009 supplementary table; 4 without survival time and 1 zero-time (406) excluded in primary analysis, zero-time sensitivity C-index 0.707."),
    ("FerrDb v2", "FerrDb v2", "http://www.zhounan.org/ferrdb/ (via current API)", "Curated gene set",
     "564 unique ferroptosis-related genes (264 driver, 238 suppressor, 9 marker, 110 unclassified)",
     "Ferroptosis gene set; activity score; intersection", "Tables S3, S4, S17; Figs. 2A, 3A, 7C, S7B, S7C",
     "478 genes detectable in the GSE84465 single-cell matrix; 522 in the GSE131928 SCP API subset."),
    ("GDSC2", "GDSC2", "Genomics of Drug Sensitivity in Cancer (GDSC2)", "Cell-line drug screening",
     "805 cell lines x 17,419 genes x 198 drugs (ln IC50)", "Drug sensitivity prediction (oncoPredict)", "Table S10; Figs. 8A-C",
     "Ridge regression per drug; TCGA expression projected to predicted IC50."),
    ("GSE84465", "GSE84465", "GEO (GPL18573)", "Smart-seq2 single-cell RNA-seq",
     "4 IDH-wild-type GBM tumors; 3,589 cells before QC, 3,542 after QC (20,809 genes)",
     "Single-cell localisation; CellChat communication", "Tables S7, S20, S21; Figs. 7A-C, 7F-H, S7A-C, S8A-E",
     "Marker-score cell-type annotation (Myeloid, Malignant, Oligodendrocyte, Astrocyte, Pericyte, Neuron)."),
    ("GSE131928 (Neftel et al.)", "GSE131928", "Broad Single Cell Portal (SCP393) public API", "Smart-seq2 and 10x single-cell RNA-seq",
     "28 IDH-wild-type GBM; 7,930 cells (6,863 malignant, 754 macrophages, 219 oligodendrocytes, 94 T cells); 522 detectable FerrDb genes",
     "Independent single-cell validation", "Table S18; Figs. 7D, 7E, S7D-F",
     "Author cell-class annotations; expression values from the SCP API; only FerrDb genes and seven core genes retrieved."),
    ("GSE243848", "GSE243848", "GEO (GPL18573)", "RNA-seq",
     "8 glioma stem-cell lines; DMSO vs RSL3 3 μM for 24 h under normoxia or hypoxia", "Perturbation validation (main)",
     "Tables S11; Figs. 8E, 8F, S9A", "DESeq2-normalised counts; paired analysis within each cell line."),
    ("GSE273549", "GSE273549", "GEO (GPL18573)", "RNA-seq",
     "5 glioma stem-cell lines from the same experiment as GSE243848", "Technical reproducibility only",
     "Table S11", "Same-line correlation r ~ 0.997; not counted as an independent validation."),
    ("GSE274090", "GSE274090", "GEO (GPL16791/GPL24676)", "RNA-seq",
     "U251MG radioresistant vs control (3 vs 3) and shIFI16 vs shNC (3 vs 3)", "Radiotherapy-resistance / IFI16 axis",
     "Tables S11; Fig. 8D", "Counts analyzed by Welch t-test on log2 values with BH correction."),
    ("CellChatDB", "CellChatDB.human", "CellChat v2.2.0.9001", "Ligand-receptor prior database",
     "Human ligand–receptor interactions", "Cell-cell communication inference", "Tables S20, S21; Figs. 7G, 7H, S8A-E",
     "nboot = 100 (all cells) or 50 (ferroptosis strata); seed 2026."),
    ("MSigDB Hallmark", "MSigDB", "msigdbr 26.2", "Curated gene sets",
     "50 Hallmark gene sets", "Pathway activity (ssGSEA) and pathway-risk correlation", "Table S15; Figs. S4F, S4G",
     "GSVA 3.0.5 ssGSEA."),
    ("DGIdb / Enrichr", "DGIdb", "DGIdb GraphQL API; Enrichr (DGIdb_Drug_Targets_2024 and DSigDB)", "Drug-gene interaction and perturbation signatures",
     "7 core genes, 41 candidates and high-risk DEGs", "Drug-target enrichment and target-direction alignment", "Table S19; Figs. S9B-D",
     "DGIdb direct interactions and Enrichr combined scores; exploratory."),
    ("PanCancer Atlas 2018", "TCGA PanCancer Atlas", "cBioPortal (LGG and GBM clinical data)", "Clinical annotation",
     "633 patients with molecular subtype calls (617 matched to the 658-patient training set)", "IDH and 1p/19q status in TCGA",
     "Table 3; Tables S13; Figs. S5D, S5G", "MGMT promoter methylation not available in this annotation."),
    ("DepMap 24Q4", "DepMap 24Q4", "DepMap (Chronos gene effect, public release)", "CRISPR-Cas9 dependency",
     "72 diffuse glioma cell lines; 1,178 pan-cancer lines for reference", "Orthogonal dependency validation", "Table S25; Figs. 9A, S10A",
     "Gene effect < -0.5 used as dependency threshold; HOTAIR not measured."),
    ("CPTAC GBM", "gbm_cptac_2021", "cBioPortal", "Proteomics and RNA-seq",
     "122 GBM tumors; 99 with paired mRNA and protein; 80 with survival and six-gene score", "Orthogonal proteomic validation",
     "Table S26; Figs. 9B,C,F, S10B-D", "No refitting; median-split and continuous score validation."),
    ("GSE236253", "GSE236253", "GEO", "RNA-seq",
     "U87 glioblastoma cells; erastin 10 μM for 72 h vs control, n = 3 vs 3", "Orthogonal perturbation validation",
     "Table S27; Figs. 9D,E", "DESeq2 analysis; log2 fold changes compared with TCGA glioma-normal directions."),
]

FIG_PROV = [
    ("Fig. 1", "Study workflow; QC and differential expression",
     "TCGA, CGGA, GEO (GSE4290/GSE147352/GSE50161/GSE13041/GSE83300/GSE16011/GSE236253), FerrDb, GDSC2, GSE84465, GSE131928, GSE243848/GSE273549/GSE274090, DepMap 24Q4, CPTAC (gbm_cptac_2021)",
     "scripts/27_compose_vector_figures.py; 40_replot_panels.R; 26_extra_vector_panels.R; 02/03/04/04b/05/06/07 scripts"),
    ("Fig. 2", "WGCNA module-trait, dendrogram, soft threshold and hub genes",
     "GSE4290 (153 gliomas), FerrDb", "scripts/08_wgcna.R; 08b_wgcna_hub_plot.R; 40_replot_panels.R"),
    ("Fig. 3", "Three-way intersection and machine-learning selection",
     "GSE4290, GSE147352, GSE50161, FerrDb, TCGA", "scripts/09_three_intersect.R; 10_ml_screen.R; 26_extra_vector_panels.R; 31_lasso_vector.R"),
    ("Fig. 4", "Risk score, KM, ROC, PH sensitivity and calibration",
     "TCGA (n = 658), GSE4290", "scripts/11_cox_model.R; 11b_ph_sensitivity.R; 26_extra_vector_panels.R"),
    ("Fig. 5", "External validation, clinical independence and molecular-marker adjustment",
     "TCGA, CGGA (325/693), GSE13041, GSE83300, GSE16011, PanCancer Atlas subtype calls", "scripts/12_validation.R; 12b_external_calibration.R; 13_clinical_independence.R; 11c_cgga_molecular.R; 11d_tcga_molecular.R"),
    ("Fig. 6", "Immune microenvironment and checkpoint genes",
     "TCGA, CGGA_693, msigdbr/Hallmark, MCP-counter and xCell marker sets", "scripts/14_immune.R; 19_immune_validation.R; 40_replot_panels.R"),
    ("Fig. 7", "Single-cell localisation and cell–cell communication",
     "GSE84465, GSE131928, CellChatDB.human, FerrDb", "scripts/15_scRNA.R; 15b_scRNA_malignant.R; 21a_fetch_neftel_scp.py; 21_scRNA_neftel.R; 23_cellchat.R; 23b_cellchat_posthoc.R; 24_cellchat_ferro_group.R; 24b_cellchat_ferro_posthoc.R"),
    ("Fig. 8", "Drug sensitivity and perturbation response",
     "GDSC2, TCGA, GSE243848, GSE273549, GSE274090", "scripts/16_drug.R; 17_perturb.R; 22/22b; 40_replot_panels.R; 31_lasso_vector.R"),
    ("Fig. 9", "Orthogonal validation in DepMap, CPTAC and GSE236253",
     "DepMap 24Q4, CPTAC GBM, GSE236253", "scripts/55_depmap_cptac_figures.R; 56_cptac_km_base.R; 27_compose_vector_figures.py"),
    ("Supplementary Figs. S1-S10", "Grouped supplementary panels",
     "Same datasets as main figures plus DepMap/CPTAC details", "scripts/26_vector_wrapper.R; 26_extra_vector_panels.R; 28_supp_panels.R; 40_replot_panels.R; 30_supp_vector_titles.R; 29_assemble_supp_figures.py"),
]

all_mapped = []
for _,_,_,files,_ in TABLES: all_mapped += files
all_csv = sorted(p.name for p in TDIR.glob("*.csv"))
unassigned = [f for f in all_csv if f not in set(all_mapped)]
print("CSV total:", len(all_csv), "mapped unique:", len(set(all_mapped)), "unassigned:", unassigned)
if unassigned:
    TABLES.append(("S_Other_tables", "Other", "Additional/derived tables", unassigned, "未归入 21 个 Table 的中间结果表。"))

HEADER_FILL = PatternFill("solid", fgColor="DCE6F1")
SECTION_FILL = PatternFill("solid", fgColor="F2F2F2")
TITLE_FONT = Font(bold=True, size=13, color="1F4E79")
SECTION_FONT = Font(bold=True, size=11, color="1F4E79")
HEADER_FONT = Font(bold=True, size=10)

def styled_row(values, font=None, fill=None, bold=False, wrap=False, size=None):
    row = []
    for v in values:
        c = Cell(ws_active, value=v)
        if font: c.font = font
        elif bold or size: c.font = Font(bold=bold, size=(size or 10))
        if fill: c.fill = fill
        if wrap: c.alignment = Alignment(wrap_text=True, vertical="top")
        row.append(c)
    return row

wb = Workbook()
ws_active = wb.active
ws_active.title = "Contents"
# -------- Contents sheet --------
mapping = {f: (sheet, lab, title) for sheet, lab, title, files, _ in TABLES for f in files}
ws_active.append(styled_row(["Supplementary Tables S1–S27 (Glioma Ferroptosis Study)"], font=TITLE_FONT))
ws_active.merge_cells(start_row=1, start_column=1, end_row=1, end_column=5)
ws_active.append([])
notes = [
    "This workbook compiles all Supplementary Tables S1–S27 for the manuscript. Each numbered table has one worksheet; where a worksheet combines several source CSV files, sections are separated by a source-file header.",
    "All values are identical to the analysis outputs in results/tables/ and were generated by the scripts listed in the Methods and in the Table S1 data-source section.",
    "Table S1 also provides the data sources and the provenance of each main and supplementary figure (which dataset and source files underlie each panel).",
    "Main Tables 1–3 (model coefficients, external validation and clinical/molecular independence) are provided in the manuscript text; Supplementary Tables S1–S27 contain the complete underlying and supporting results.",
    "Abbreviations: logFC, log2 fold change; adj.P.Val / P_adj, Benjamini–Hochberg-adjusted P value; HR, hazard ratio; CI, confidence interval; AUC, area under the ROC curve; O/E, observed-to-expected ratio; RMST, restricted mean survival time; DCA, decision curve analysis.",
    "Figure files: main Figures 1–9 and Supplementary Figures S1–S10 are provided as vector PDFs in results/figures_main_vector/ and results/figures_supp_vector/; individual panel PDFs are in results/figures_vector/.",
]
for n in notes:
    ws_active.append(styled_row([n], wrap=True, size=9))
    r = ws_active.max_row
    ws_active.merge_cells(start_row=r, start_column=1, end_row=r, end_column=5)
    ws_active.row_dimensions[r].height = 30
ws_active.append([])
ws_active.append(styled_row(["Table", "Worksheet", "Title", "Source CSV files", "Description"], font=HEADER_FONT, fill=HEADER_FILL, wrap=True))
for sheet, lab, title, files, desc in TABLES:
    ws_active.append(styled_row([lab, sheet, title, "; ".join(files), desc], wrap=True, size=9))
ws_active.column_dimensions["A"].width = 10
ws_active.column_dimensions["B"].width = 28
ws_active.column_dimensions["C"].width = 55
ws_active.column_dimensions["D"].width = 65
ws_active.column_dimensions["E"].width = 55
ws_active.freeze_panes = "A5"
ws_active.sheet_view.showGridLines = False

# -------- 数据 sheets --------
from openpyxl.utils import get_column_letter
for sheet, lab, title, files, desc in TABLES:
    ws_active = wb.create_sheet(sheet)
    ws_active.append(styled_row([f"{lab}. {title}"], font=TITLE_FONT))
    ws_active.append(styled_row([desc], wrap=True, size=9))
    ws_active.append([])
    ws_active.sheet_view.showGridLines = False
    if sheet == "S1_QC_probe_annotation":
        ws_active.append(styled_row(["A. Study datasets, data sources and sample composition"], font=SECTION_FONT, fill=SECTION_FILL, size=11))
        ws_active.append(styled_row(["Dataset/cohort", "Accession/ID", "Source/portal", "Platform/type",
                                    "Sample composition (n)", "Role in analysis", "Related figures/tables", "Notes"],
                                   font=HEADER_FONT, fill=HEADER_FILL, wrap=True))
        for row in DATA_SOURCES:
            ws_active.append(styled_row(list(row), wrap=True, size=9))
        ws_active.append([])
        ws_active.append(styled_row(["B. Provenance of main and supplementary figures"], font=SECTION_FONT, fill=SECTION_FILL, size=11))
        ws_active.append(styled_row(["Figure", "Content/panels", "Dataset/source", "Source files/scripts"],
                                   font=HEADER_FONT, fill=HEADER_FILL, wrap=True))
        for row in FIG_PROV:
            ws_active.append(styled_row(list(row), wrap=True, size=9))
        ws_active.append([])
        ws_active.append(styled_row(["C. GSE4290 probe-to-gene annotation"], font=SECTION_FONT, fill=SECTION_FILL, size=11))
        ws_active.freeze_panes = "A6"
    maxcols = 8 if sheet == "S1_QC_probe_annotation" else 1
    for fn in files:
        fpath = TDIR / fn
        if not fpath.exists():
            ws_active.append(styled_row([f"MISSING FILE: {fn}"], font=Font(color="FF0000", bold=True)))
            continue
        df = pd.read_csv(fpath, low_memory=False)
        n, k = df.shape
        ws_active.append(styled_row([f"Source: {fn}  ({n} rows × {k} columns)"], font=SECTION_FONT, fill=SECTION_FILL, wrap=False, size=10))
        ws_active.append(styled_row(list(df.columns), font=HEADER_FONT, fill=HEADER_FILL, wrap=True))
        rows_iter = df.itertuples(index=False, name=None)
        for r in rows_iter:
            vals = []
            for v in r:
                if v is None: vals.append(None)
                elif isinstance(v, float):
                    vals.append(None if math.isnan(v) else v)
                else:
                    vals.append(v)
            ws_active.append(vals)
        maxcols = max(maxcols, k)
        ws_active.append([])
    if sheet == "S1_QC_probe_annotation":
        s1_widths = [24, 18, 30, 22, 45, 35, 40, 35]
        for ci, w in enumerate(s1_widths, start=1):
            ws_active.column_dimensions[get_column_letter(ci)].width = w
    else:
        for ci in range(1, min(maxcols, 60) + 1):
            letter = get_column_letter(ci)
            ws_active.column_dimensions[letter].width = 22 if ci == 1 else 15
    ws_active.freeze_panes = "A6" if sheet == "S1_QC_probe_annotation" else "A4"

wb.save(OUT)
print("saved", OUT, os.path.getsize(OUT)/1e6, "MB")
