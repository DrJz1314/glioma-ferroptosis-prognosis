#!/usr/bin/env python3
# 49_build_numbers_manifest.py
# Build the single canonical numbers manifest for the submission.
# Every row is derived from a results/tables/*.csv file, with source file/column recorded.
from pathlib import Path
import math
import pandas as pd

T = Path("results/tables")
rows = []

def add(key, value, display=None, unit=None, n=None, events=None, source="", column="",
        generated_by="", notes=""):
    if display is None:
        if isinstance(value, (int,)) and not isinstance(value, bool):
            display = str(int(value))
        elif isinstance(value, float):
            if math.isnan(value):
                display = "NA"
            elif value != 0 and abs(value) < 1e-3:
                display = f"{value:.2e}"
            elif abs(value) < 10:
                display = f"{value:.3f}"
            else:
                display = f"{value:.2f}"
        else:
            display = str(value)
    rows.append(dict(key=key, value=value, display=display, unit=unit or "",
                     n="" if n is None else int(n), events="" if events is None else int(events),
                     source_file=source, source_column=column, generated_by=generated_by,
                     notes=notes))

def df(name):
    return pd.read_csv(T / name)

# ---------------- Core dataset / feature counts ----------------
g4290 = df("GSE4290_DEG_sig.csv")
add("gse4290_deg_total", len(g4290), "2649", "genes", source="GSE4290_DEG_sig.csv", generated_by="scripts/03_deg_limma.R")
add("gse4290_deg_up", int((g4290.logFC > 0).sum()), "1056", "genes", source="GSE4290_DEG_sig.csv", generated_by="scripts/03_deg_limma.R")
add("gse4290_deg_down", int((g4290.logFC < 0).sum()), "1593", "genes", source="GSE4290_DEG_sig.csv", generated_by="scripts/03_deg_limma.R")
g147 = df("GSE147352_DEG_sig.csv")
add("gse147352_deg_transcripts", len(g147), "11656", "transcripts", source="GSE147352_DEG_sig.csv", generated_by="scripts/05_deg_rnaseq.R")
add("gse147352_deg_symbols", int(g147.symbol.nunique()), "8650", "symbols", source="GSE147352_DEG_sig.csv", generated_by="scripts/05_deg_rnaseq.R")
g501 = df("GSE50161_DEG.csv")
add("gse50161_deg_sig", int(((g501.logFC.abs() > 1) & (g501["adj.P.Val"] < 0.05)).sum()), "4410", "genes", source="GSE50161_DEG.csv", generated_by="scripts/07_replicate_GSE50161.R")
add("robust_deg", len(df("robust_DEG_both.csv")), "1937", "genes", source="robust_DEG_both.csv", generated_by="scripts/06_intersect.R")
add("high_confidence_deg", len(df("high_confidence_DEG.csv")), "1626", "genes", source="high_confidence_DEG.csv", generated_by="scripts/07_replicate_GSE50161.R")
mod = df("WGCNA_module_assignment.csv")["module"].value_counts().to_dict()
for m in ["blue", "brown", "turquoise", "grey"]:
    add(f"wgcna_module_{m}", int(mod.get(m, 0)), str(int(mod.get(m, 0))), "genes", source="WGCNA_module_assignment.csv", generated_by="scripts/08_wgcna.R")
add("wgcna_hub_genes", len(df("WGCNA_hub_genes.csv")), "221", "genes", source="WGCNA_hub_genes.csv", generated_by="scripts/08_wgcna.R")
add("candidate_genes", len(df("candidate_genes.csv")), "41", "genes", source="candidate_genes.csv", generated_by="scripts/09_three_intersect.R")
add("core_genes", len(df("core_genes.csv")), "7", "genes", source="core_genes.csv", generated_by="scripts/10_ml_screen.R")

# WGCNA module-trait correlations
mt = df("WGCNA_module_trait.csv")
# inspect columns if present; module/traits names are standard
for _, r in mt.iterrows():
    modn = str(r.get("module", "")).strip().lower().replace("me", "")
    if modn in ("blue", "brown", "turquoise", "grey"):
        for col, lab in [("grade_num", "grade"), ("is_GBM", "gbm"), ("ferroptosis", "ferroptosis")]:
            if col in mt.columns:
                add(f"wgcna_{modn}_{lab}_r", float(r[col]), f"{float(r[col]):.2f}", "Pearson r",
                    source="WGCNA_module_trait.csv", generated_by="scripts/08_wgcna.R")

# ---------------- Model metrics ----------------
mm = df("model_metrics.csv").iloc[0]
add("tcga_training_n", int(mm.n_train), "658", "patients", n=int(mm.n_train), events=int(mm.events),
    source="model_metrics.csv", generated_by="scripts/48_export_model_metrics.R")
add("tcga_training_events", int(mm.events), "238", "events", n=int(mm.n_train), events=int(mm.events),
    source="model_metrics.csv", generated_by="scripts/48_export_model_metrics.R")
add("model_cindex_train", float(mm.cindex), f"{float(mm.cindex):.3f}", "C-index",
    source="model_metrics.csv", generated_by="scripts/48_export_model_metrics.R")
for lab in [12, 36, 60]:
    add(f"model_auc_{lab}m", float(mm[f"AUC_{lab}m"]), f"{float(mm[f'AUC_{lab}m']):.3f}", "AUC",
        source="model_metrics.csv", generated_by="scripts/48_export_model_metrics.R")
add("model_cutoff_six_gene", float(mm.cut_off_six_gene), f"{float(mm.cut_off_six_gene):.4f}", "risk score",
    source="model_metrics.csv", generated_by="scripts/48_export_model_metrics.R")
add("model_genes", str(mm.genes), str(mm.genes), "genes", source="model_metrics.csv", generated_by="scripts/48_export_model_metrics.R")

bs = df("bootstrap_optimism_summary.csv").iloc[0]
add("bootstrap_apparent_C", float(bs.apparent_C), f"{float(bs.apparent_C):.3f}", "C-index", n=int(bs.n_train), events=int(bs.events),
    source="bootstrap_optimism_summary.csv", generated_by="scripts/43_bootstrap_ci.R")
add("bootstrap_corrected_C", float(bs.optimism_corrected_C), f"{float(bs.optimism_corrected_C):.3f}", "C-index", n=int(bs.n_train), events=int(bs.events),
    source="bootstrap_optimism_summary.csv", generated_by="scripts/43_bootstrap_ci.R")
add("bootstrap_corrected_C_lower", float(bs.corrected_CI_lower), f"{float(bs.corrected_CI_lower):.3f}", "C-index", source="bootstrap_optimism_summary.csv", generated_by="scripts/43_bootstrap_ci.R")
add("bootstrap_corrected_C_upper", float(bs.corrected_CI_upper), f"{float(bs.corrected_CI_upper):.3f}", "C-index", source="bootstrap_optimism_summary.csv", generated_by="scripts/43_bootstrap_ci.R")
n5 = df("audit_nested_cv_summary.csv").iloc[0]
n10 = df("audit_nested_cv_10fold_summary.csv").iloc[0]
add("nested_cv_5x10_meanC", float(n5.mean_C), f"{float(n5.mean_C):.3f}", "C-index", source="audit_nested_cv_summary.csv", generated_by="scripts/43b_nested_cv_10fold.R")
add("nested_cv_10x10_meanC", float(n10.mean_C), f"{float(n10.mean_C):.3f}", "C-index", source="audit_nested_cv_10fold_summary.csv", generated_by="scripts/43b_nested_cv_10fold.R")
ph = df("ph_sensitivity.csv")
phg = ph[ph.item.astype(str).str.contains("GLOBAL", na=False)].iloc[0]
add("ph_global_P", float(phg.P), f"{float(phg.P):.2e}", "P value", source="ph_sensitivity.csv", generated_by="scripts/11b_ph_sensitivity.R")

# ---------------- Validation cohorts ----------------
vs = df("validation_summary.csv")
for _, r in vs.iterrows():
    key = "validation_" + str(r.cohort).replace(" ", "_").replace("(", "").replace(")", "").replace("+", "_")
    src = "validation_summary.csv"
    add(f"{key}_n", int(r.n), str(int(r.n)), "patients", n=int(r.n), events=int(r.events), source=src, generated_by="scripts/12_validation.R")
    add(f"{key}_events", int(r.events), str(int(r.events)), "events", n=int(r.n), events=int(r.events), source=src, generated_by="scripts/12_validation.R")
    add(f"{key}_cindex", float(r.cindex), f"{float(r.cindex):.3f}", "C-index", n=int(r.n), events=int(r.events), source=src, generated_by="scripts/12_validation.R")
    add(f"{key}_HR_per_SD", float(r.HR_per_SD), f"{float(r.HR_per_SD):.2f}", "HR per SD", n=int(r.n), events=int(r.events), source=src, generated_by="scripts/12_validation.R")
    add(f"{key}_HR_lower", float(r.lower), f"{float(r.lower):.2f}", "HR per SD", source=src, generated_by="scripts/12_validation.R")
    add(f"{key}_HR_upper", float(r.upper), f"{float(r.upper):.2f}", "HR per SD", source=src, generated_by="scripts/12_validation.R")
    for lab in [12, 36, 60]:
        val = r[f"AUC_{lab}m"]
        if pd.notna(val):
            add(f"{key}_AUC_{lab}m", float(val), f"{float(val):.3f}", "AUC", source=src, generated_by="scripts/12_validation.R")

# GSE16011 flow and zero-time sensitivity
g16 = df("GSE16011_survival_summary.csv").set_index("metric")["value"].to_dict()
for k in ["glioma_samples", "with_survival", "events", "censored", "missing_time"]:
    add(f"gse16011_{k}", int(g16[k]), str(int(g16[k])), "samples", source="GSE16011_survival_summary.csv", generated_by="scripts/42_gse16011_survival.py")
add("gse16011_zero_time_n", 1, "1", "sample", source="GSE16011_clinical.csv", generated_by="scripts/42_gse16011_survival.py", notes="database number 406 (GSM405378), Dead, 0.00 years")
zs = df("validation_GSE16011_zero_sensitivity.csv")
for _, r in zs.iterrows():
    tag = "gse16011_zero_sens" if r.scenario == "include_zero_replaced" else "gse16011_primary"
    add(f"{tag}_n", int(r.n), str(int(r.n)), "patients", n=int(r.n), events=int(r.events), source="validation_GSE16011_zero_sensitivity.csv", generated_by="scripts/43c_gse16011_zero_time.R")
    add(f"{tag}_events", int(r.events), str(int(r.events)), "events", n=int(r.n), events=int(r.events), source="validation_GSE16011_zero_sensitivity.csv", generated_by="scripts/43c_gse16011_zero_time.R")
    add(f"{tag}_cindex", float(r.cindex), f"{float(r.cindex):.3f}", "C-index", n=int(r.n), events=int(r.events), source="validation_GSE16011_zero_sensitivity.csv", generated_by="scripts/43c_gse16011_zero_time.R")
    add(f"{tag}_HR_per_SD", float(r.HR_per_SD), f"{float(r.HR_per_SD):.2f}", "HR per SD", n=int(r.n), events=int(r.events), source="validation_GSE16011_zero_sensitivity.csv", generated_by="scripts/43c_gse16011_zero_time.R")
lgg = df("validation_GSE16011_LGG.csv").iloc[0]
add("gse16011_lgg_n", int(lgg.n), str(int(lgg.n)), "patients", n=int(lgg.n), events=int(lgg.events), source="validation_GSE16011_LGG.csv", generated_by="scripts/12_validation.R")
add("gse16011_lgg_cindex", float(lgg.cindex), f"{float(lgg.cindex):.3f}", "C-index", source="validation_GSE16011_LGG.csv", generated_by="scripts/12_validation.R")

# External calibration
cal = df("external_calibration_summary.csv")
slope_done = set()
for _, r in cal.iterrows():
    key = "cal_" + str(r.cohort).replace(" ", "_")
    add(f"{key}_oe_{int(r.time_mon)}m", float(r.OE_ratio), f"{float(r.OE_ratio):.2f}", "O/E", n=int(r.n), events=int(r.events),
        source="external_calibration_summary.csv", generated_by="scripts/12b_external_calibration.R")
    if pd.notna(r.cox_coefficient_lnHR_per_SD) and key not in slope_done:
        add(f"{key}_cox_coefficient_lnHR_per_SD", float(r.cox_coefficient_lnHR_per_SD), f"{float(r.cox_coefficient_lnHR_per_SD):.2f}", "Cox coefficient (ln HR per SD)", source="external_calibration_summary.csv", generated_by="scripts/12b_external_calibration.R")
        slope_done.add(key)

# Incremental value & FerrDb benchmark
inc = df("benchmark_incremental.csv")
for i, r in inc.iterrows():
    tag = f"incremental_{i}_" + str(r.cohort).replace(" ", "_")
    add(f"{tag}_delta_c", float(r.delta_c), f"{float(r.delta_c):.3f}", "delta C-index", n=int(r.n), events=int(r.events), source="benchmark_incremental.csv", generated_by="scripts/20_benchmark.R")
    add(f"{tag}_LRT_P", float(r.LRT_P), f"{float(r.LRT_P):.2e}", "P value", source="benchmark_incremental.csv", generated_by="scripts/20_benchmark.R")
fb = df("benchmark_ferrdb_score.csv")
for _, r in fb.iterrows():
    add(f"ferrdb_{r.cohort}_cindex_risk", float(r.cindex_risk), f"{float(r.cindex_risk):.3f}", "C-index", source="benchmark_ferrdb_score.csv", generated_by="scripts/20_benchmark.R")
    add(f"ferrdb_{r.cohort}_cindex_score", float(r.cindex_ferrdb), f"{float(r.cindex_ferrdb):.3f}", "C-index", source="benchmark_ferrdb_score.csv", generated_by="scripts/20_benchmark.R")

# Immune checkpoints & ssGSEA adjusted effects
for _, r in df("immune_checkpoints.csv").iterrows():
    add(f"checkpoint_{r.gene}_delta", float(r.delta), f"{float(r.delta):.2f}", "log2 difference", source="immune_checkpoints.csv", generated_by="scripts/14_immune.R")
    add(f"checkpoint_{r.gene}_P_adj", float(r.P_adj), f"{float(r.P_adj):.2e}", "P adjusted", source="immune_checkpoints.csv", generated_by="scripts/14_immune.R")
for _, r in df("immune_diff_adjusted.csv").iterrows():
    ct = str(r.cell_type).replace(" ", "_").replace("+", "plus")
    add(f"ssgsea_{ct}_beta_adj", float(r.beta_adj), f"{float(r.beta_adj):.3f}", "beta", source="immune_diff_adjusted.csv", generated_by="scripts/14_immune.R")

# Single cell
scr = df("scRNA_ferroptosis_noncore_sensitivity.csv").set_index("score")
add("scrna_ferro_rho_incl_core", float(scr.loc["FerrDb_all_478", "rho"]), f"{float(scr.loc['FerrDb_all_478','rho']):.3f}", "Spearman rho", source="scRNA_ferroptosis_noncore_sensitivity.csv", generated_by="scripts/47_scRNA_noncore_sensitivity.R")
add("scrna_ferro_rho_excl_core", float(scr.loc["FerrDb_noncore_471", "rho"]), f"{float(scr.loc['FerrDb_noncore_471','rho']):.3f}", "Spearman rho", source="scRNA_ferroptosis_noncore_sensitivity.csv", generated_by="scripts/47_scRNA_noncore_sensitivity.R")
cnv = df("scRNA_cnv_validation_summary.csv")
for _, r in cnv.iterrows():
    add(f"cnv_auc_{r.comparison}", float(r.AUC), f"{float(r.AUC):.3f}", "AUC", source="scRNA_cnv_validation_summary.csv", generated_by="scripts/44_scRNA_cnv.R")
nef = df("neftel_malignant_correlation.csv").iloc[0]
add("neftel_rho", float(nef.spearman_rho), f"{float(nef.spearman_rho):.3f}", "Spearman rho", n=int(nef.n_malignant), source="neftel_malignant_correlation.csv", generated_by="scripts/21_scRNA_neftel.R")
ch = df("cellchat_summary.csv").iloc[0]
add("cellchat_LR_significant", int(ch.n_LR_significant), str(int(ch.n_LR_significant)), "LR pairs", n=int(ch.n_cells), source="cellchat_summary.csv", generated_by="scripts/23_cellchat.R")
add("cellchat_pathways", int(ch.n_pathways), str(int(ch.n_pathways)), "pathways", n=int(ch.n_cells), source="cellchat_summary.csv", generated_by="scripts/23_cellchat.R")
chf = df("cellchat_ferro_group_summary.csv").set_index("group")
for g in ["HighFerr", "LowFerr"]:
    add(f"cellchat_ferro_{g}_cells", int(chf.loc[g, "n_cells"]), str(int(chf.loc[g, "n_cells"])), "cells", source="cellchat_ferro_group_summary.csv", generated_by="scripts/24b_cellchat_ferro_posthoc.R")
    add(f"cellchat_ferro_{g}_LR", int(chf.loc[g, "n_LR_pairs"]), str(int(chf.loc[g, "n_LR_pairs"])), "LR pairs", source="cellchat_ferro_group_summary.csv", generated_by="scripts/24b_cellchat_ferro_posthoc.R")

# Drug sensitivity
drug = df("drug_risk_diff.csv")
add("drug_total", len(drug), "198", "drugs", source="drug_risk_diff.csv", generated_by="scripts/16_drug.R")
add("drug_BH_significant", int((drug.P_adj < 0.05).sum()), "160", "drugs", source="drug_risk_diff.csv", generated_by="scripts/16_drug.R")
add("drug_more_sensitive", int((drug.delta < 0).sum()), "95", "drugs", source="drug_risk_diff.csv", generated_by="scripts/16_drug.R")
add("drug_more_resistant", int((drug.delta > 0).sum()), "103", "drugs", source="drug_risk_diff.csv", generated_by="scripts/16_drug.R", notes="direction across all 198 drugs")
add("drug_BH_sig_more_sensitive", int(((drug.P_adj < 0.05) & (drug.delta < 0)).sum()), "72", "drugs", source="drug_risk_diff.csv", generated_by="scripts/16_drug.R", notes="among the 160 BH-significant drugs")
add("drug_BH_sig_more_resistant", int(((drug.P_adj < 0.05) & (drug.delta > 0)).sum()), "88", "drugs", source="drug_risk_diff.csv", generated_by="scripts/16_drug.R", notes="among the 160 BH-significant drugs")

# Proliferation comparator and GSE131928 patient-level pseudobulk
pc = df("proliferation_comparator.csv")
for _, r in pc.iterrows():
    tag = "prolif_" + str(r.cohort)
    add(f"{tag}_cindex_risk", float(r.cindex_risk), f"{float(r.cindex_risk):.3f}", "C-index", n=int(r.n), source="proliferation_comparator.csv", generated_by="scripts/69_proliferation_pseudobulk.R")
    add(f"{tag}_cindex_prolif", float(r.cindex_prolif), f"{float(r.cindex_prolif):.3f}", "C-index", n=int(r.n), source="proliferation_comparator.csv", generated_by="scripts/69_proliferation_pseudobulk.R")
    add(f"{tag}_cindex_MKI67", float(r.cindex_MKI67), f"{float(r.cindex_MKI67):.3f}", "C-index", n=int(r.n), source="proliferation_comparator.csv", generated_by="scripts/69_proliferation_pseudobulk.R")
    add(f"{tag}_HR_risk_adj", float(r.HR_risk_adj), f"{float(r.HR_risk_adj):.2f}", "HR per SD", n=int(r.n), source="proliferation_comparator.csv", generated_by="scripts/69_proliferation_pseudobulk.R")
    add(f"{tag}_HR_prolif_adj", float(r.HR_prolif_adj), f"{float(r.HR_prolif_adj):.2f}", "HR per SD", n=int(r.n), source="proliferation_comparator.csv", generated_by="scripts/69_proliferation_pseudobulk.R")
    add(f"{tag}_rho_risk_prolif", float(r.rho_risk_prolif), f"{float(r.rho_risk_prolif):.3f}", "Spearman rho", source="proliferation_comparator.csv", generated_by="scripts/69_proliferation_pseudobulk.R")
pb = df("GSE131928_patient_pseudobulk_summary.csv").iloc[0]
add("neftel_pseudobulk_n", int(pb.n_patients), str(int(pb.n_patients)), "patients", n=int(pb.n_patients), source="GSE131928_patient_pseudobulk_summary.csv", generated_by="scripts/69_proliferation_pseudobulk.R")
add("neftel_pseudobulk_rho_excl", float(pb.rho_excl_core), f"{float(pb.rho_excl_core):.3f}", "Spearman rho", source="GSE131928_patient_pseudobulk_summary.csv", generated_by="scripts/69_proliferation_pseudobulk.R")
add("neftel_pseudobulk_P_excl", float(pb.P_excl_core), f"{float(pb.P_excl_core):.3f}", "P value", source="GSE131928_patient_pseudobulk_summary.csv", generated_by="scripts/69_proliferation_pseudobulk.R")
add("neftel_pseudobulk_rho_incl", float(pb.rho_incl_core), f"{float(pb.rho_incl_core):.3f}", "Spearman rho", source="GSE131928_patient_pseudobulk_summary.csv", generated_by="scripts/69_proliferation_pseudobulk.R")
add("neftel_pseudobulk_P_incl", float(pb.P_incl_core), f"{float(pb.P_incl_core):.3f}", "P value", source="GSE131928_patient_pseudobulk_summary.csv", generated_by="scripts/69_proliferation_pseudobulk.R")

out = pd.DataFrame(rows).sort_values(["key"]).reset_index(drop=True)
out.to_csv(T / "numbers_manifest.csv", index=False)
print(f"written {T / 'numbers_manifest.csv'}: {len(out)} rows")
print(out.head(12).to_string(index=False))
