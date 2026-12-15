# Glioma Ferroptosis Prognostic Model

Code repository accompanying the manuscript **"Identification of ferroptosis-related core genes and a prognostic risk model for glioma: a multi-cohort, single-cell and perturbation analysis"**.

## Overview

This repository contains the complete analysis pipeline in R (v4.6.2) and Python (v3.11) for:

- multi-cohort differential expression of ferroptosis-related genes (TCGA, CGGA, GEO);
- WGCNA co-expression network analysis;
- machine-learning feature selection (LASSO-Cox, random survival forest, XGBoost, bootstrap stability);
- six-gene Cox prognostic model construction, external validation, calibration and decision-curve analysis;
- clinical and molecular-subtype adjustment (IDH, 1p/19q, MGMT);
- immune microenvironment deconvolution (ssGSEA, MCP-counter, xCell);
- single-cell RNA-seq analysis (GSE84465, GSE131928/Neftel et al.);
- CellChat cell-cell communication analysis;
- drug sensitivity prediction (GDSC2/oncoPredict) and drug-target enrichment (DGIdb, Enrichr);
- perturbation/radiotherapy-resistance analyses (GSE243848, GSE273549, GSE274090);
- three audit analyses: comparison with published ferroptosis signatures, WGCNA circularity sensitivity, and nested cross-validation.

## Data sources

All data are publicly available:

| Data | Source |
|---|---|
| TCGA-LGG/GBM | UCSC Xena (HiSeqV2, log2(RSEM+1)) |
| CGGA mRNAseq_325 / mRNAseq_693 | http://www.cgga.org.cn |
| GSE4290, GSE147352, GSE50161, GSE13041, GSE83300 | GEO |
| GSE84465, GSE131928 | GEO |
| GSE243848, GSE273549, GSE274090 | GEO |
| FerrDb v2 | http://www.zhounan.org/ferrdb |
| GDSC2 | https://www.cancerrxgene.org |
| DGIdb / Enrichr / MSigDB Hallmark | public databases |

Raw data files are **not** redistributed in this repository because of their size. See `01_download_geo.R` and the manuscript Methods for accessions and download details.

## Repository layout

All analysis scripts (R and Python) are stored in the repository root because the repository was populated through GitHub's web uploader. The script names follow the analysis steps in the manuscript.

## Analysis pipeline (recommended order)

```bash
Rscript 00_install_packages.R
Rscript 00_check_env.R

# Data acquisition and QC
Rscript 01_download_geo.R
Rscript 01b_verify_downloads.R
Rscript 02b_make_pheno.R
Rscript 02_qc_chip.R

# Differential expression and enrichment
Rscript 03_deg_limma.R
Rscript 04_enrich.R
Rscript 05_deg_rnaseq.R
Rscript 06_intersect.R
Rscript 07_replicate_GSE50161.R

# WGCNA and candidate genes
Rscript 08_wgcna.R
Rscript 08b_prep_tcga.R
Rscript 09_three_intersect.R
Rscript 10_ml_screen.R

# Prognostic model and validation
Rscript 11_cox_model.R
Rscript 12a_prep_validation.R && Rscript 12_validation.R
Rscript 12b_external_calibration.R
Rscript 13_clinical_independence.R

# Immune, single-cell, perturbation, drug and communication analyses
Rscript 14_immune.R
Rscript 15_scRNA.R && Rscript 15b_scRNA_malignant.R
Rscript 16_drug.R
Rscript 17_perturb.R
Rscript 18_pathway_risk.R
Rscript 19_immune_validation.R
Rscript 20_benchmark.R
python3 21a_fetch_neftel_scp.py && Rscript 21_scRNA_neftel.R
Rscript 22_drug_target.R && Rscript 22b_drug_target_relabel.R
Rscript 23_cellchat.R && Rscript 23b_cellchat_posthoc.R
Rscript 24_cellchat_ferro_group.R && Rscript 24b_cellchat_ferro_posthoc.R

# Audit analyses
Rscript 34_audit_signature_benchmark.R
Rscript 35_audit_wgcna_circularity.R
Rscript 36_audit_nested_cv.R

# Vector figure assembly, WGCNA module labelling and supplementary tables
Rscript 26_extra_vector_panels.R
python3 27_compose_vector_figures.py
Rscript 28_supp_panels.R
python3 29_assemble_supp_figures.py
Rscript 30_supp_vector_titles.R
Rscript 32_build_excel.py
Rscript 39_rebuild_workflow.R
Rscript 40_replot_panels.R
Rscript 41_wgcna_relabel.R
```

## WGCNA module naming

WGCNA assigns arbitrary colours to co-expression modules. In the manuscript, modules are labelled by their WGCNA colour plus a descriptive biological programme supported by GO-BP enrichment of module genes: **Blue (ECM/angiogenic)**, **Brown (cell-cycle/mitosis)**, **Turquoise (neuronal/synaptic)**, and **Grey (unassigned genes)**. The mapping and enrichment statistics are recorded in `WGCNA_module_annotation.csv` and `WGCNA_module_GO_BP.csv` (Supplementary Table S3), and the plotting scripts `40_replot_panels.R` / `41_wgcna_relabel.R` implement these labels.

All random seeds are fixed to 2026. Intermediate and result files are written to `data/`, `results/tables/`, `results/figures/` and `results/logs/`.

## Main findings (brief)

- 2,649 DEGs in GSE4290; 1,937 direction-consistent DEGs across GSE4290/GSE147352; 1,626 high-confidence DEGs across three cohorts.
- WGCNA identified four modules, named by colour plus GO-BP biological programme: Blue (ECM/angiogenic), Brown (cell-cycle/mitosis), Turquoise (neuronal/synaptic) and Grey (unassigned); the Blue (ECM/angiogenic) module correlated with ferroptosis activity (rho = 0.79) and WHO grade (rho = 0.64).
- Intersecting high-confidence DEGs, WGCNA hubs and FerrDb yielded 41 candidate genes; machine-learning stability selection yielded seven core genes (KIF20A, TIMP1, CAPG, HOTAIR, STEAP3, GALNT14, GLS2).
- Backward AIC selection produced a six-gene Cox model (KIF20A, TIMP1, CAPG, GLS2, HOTAIR, GALNT14): training C-index 0.857; external C-index 0.752/0.715 (CGGA325/693), 0.548 (GSE13041), 0.627 (GSE83300).
- The score remained independently associated with survival after adjustment for clinical and molecular covariates, though with attenuated effect size.
- The prognostic value was robust to WGCNA circularity sensitivity, nested cross-validation and comparison with three published ferroptosis signatures.

## Notes

- Scripts were written for macOS R runs; paths may need adjustment for other systems.
- The supplied code is for reproducibility of the manuscript analyses only and is not intended for clinical decision-making.
- Correspondence: add corresponding author details before publication.
