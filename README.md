# 胶质瘤铁死亡课题 · 工作目录说明

> 说明：本 README 为本地工作目录说明。在 GitHub 仓库（https://github.com/DrJz1314/glioma-ferroptosis-prognosis）中，所有脚本位于仓库根目录（等价于本地 `scripts/` 目录），不包含 `data/`、`results/` 与文档文件；审稿修订新增与更新的脚本见下方「2026-12-15 审稿修订交付摘要（v2）」。

## 2026-12-17 当前唯一交付版本（投稿/审稿以这些文件为准）

- 主稿：`论文完整投稿稿.docx`（含完整 Methods、Results、Discussion、Declarations、References、Figure legends、Tables 1–3、Supplementary legends）
- 方法/结果草稿：`论文Methods与Results草稿.docx`
- 引言/讨论草稿：`论文Introduction与Discussion草稿.docx`
- 补充表：`Supplementary_Tables_S1-S27.xlsx`（136 个来源 CSV 全部映射，含 Contents）
- 主图（矢量 PDF，9 张）：`results/figures_main_vector/Fig1_Discovery_and_DEG.pdf` … `Fig9_Orthogonal_validation.pdf`，合并版 `Main_Figures_1-9_vector.pdf`
- 补充图（矢量 PDF，10 张）：`results/figures_supp_vector/Supplementary_Figures_S1-S10_vector.pdf`
- 数字唯一来源：`results/tables/numbers_manifest.csv`；一致性检查：`scripts/50_check_numbers_consistency.py` → `results/tables/numbers_consistency_report.csv`（当前 157/157 通过）
- GSE16011 真实临床来源：`data/raw/GSE16011_supp_tables.pdf`（Gravendeel et al., Cancer Research 2009 补充表）；GEO 仅用于表达矩阵/平台信息
- 第一份报告、第二版完整报告、旧版分析方案属于历史过程文件，部分早期统计值（如旧 bootstrap 校准值、旧四队列表）不代表当前投稿数字，请勿直接引用；一切以本清单和 `numbers_manifest.csv` 为准。

## 2026-12-17 正交验证与最终同步（v3）

- 新增 DepMap 24Q4、CPTAC GBM（cBioPortal `gbm_cptac_2021`）与 GSE236253（U87 erastin 72 h）三项正交验证，写入主稿 Results 3.9、Methods 2.17、Discussion 与 Fig. 9 / Fig. S10。
- 关键结果：KIF20A 在 72 个弥漫性胶质瘤细胞系中 62.5% 为依赖（Chronos < −0.5），STEAP3/GLS2 为 1.4%，其余核心基因为 0%；CPTAC 中 KIF20A/TIMP1/CAPG/STEAP3/GLS2 的 mRNA–蛋白 ρ=0.62–0.84（GALNT14 0.18）；六基因 mRNA 评分 n=80 HR/SD 1.37（95% CI 1.07–1.77，P=0.014，C=0.583，中位分组 log-rank P=0.0043），四蛋白代理 n=87 HR 1.09（P=0.48）；GSE236253 6,707 个基因 FDR<0.05（3,288 上调/3,419 下调），KIF20A log2FC −4.35、STEAP3 −1.13、CAPG −0.32、GLS2 −1.24、TIMP1 +0.64、HOTAIR +2.09（FDR 0.32）。
- 新增/更新脚本：`scripts/53_*.R`、`54_*.R`、`55_depmap_cptac_figures.R`、`56_cptac_km_base.R`、`58_patch_main_manuscript_orthogonal.py`、`59_patch_draft_docs_orthogonal.py`、`69_proliferation_pseudobulk.R`、`70_final_reviews_round2.py`、`71_fix_added_paragraph_formatting.py`；主图为 9 张矢量 PDF（Fig. 9 正交验证），补充图为 10 张（S1–S10），补充表为 S1–S27；最终版已加入增殖比较与患者级 pseudobulk 结果；`Supplementary_Tables_S1-S27.xlsx` 共 136 个 CSV 全部映射。
- 2026-12-17 最终核对（修订版 2.3，P0/P1 修回）：工作流 Fig1A 已更新（153 例 WGCNA、CGGA 222/404、六 GEO、五外部队列、增殖比较与正交验证）；Fig1A/S1A 已重拼；GSE4290 基因数统一为 23,520；增殖 comparator 与 GSE131928 患者级 pseudobulk 已写入摘要/方法/结果/讨论，并补齐 Table S4/S18 映射（136 CSV）；一致性检查 157/157 通过。
- 2026-12-17 最终核对：在增殖比较（TCGA risk C 0.857 vs proliferation 0.703 vs MKI67 0.681；mutually adjusted risk HR 4.81，proliferation HR 0.98 P=0.85）与 GSE131928 患者级 pseudobulk（27 例，rho 0.263，P=0.185）补充后重建 Excel/manifest；`GSE4290` 基因数统一为 23,520。
- 2026-12-17 最终核对：同步 `scripts/61_fix_doc_consistency.py`、`scripts/62_update_title_abstract_refs.py`、`scripts/65_fix_immune_concordance.R` 及更新后的 28/32/49/50/58/59 脚本；修正 CPTAC 调整变量仅为 age+sex（adj HR 1.47，P=0.011）；统一正文格式与摘要/图注；一致性检查 **157/157 通过**。
- 2026-12-17 第三轮审稿六项修正：Table 2 脚注更正为 HOTAIR 仅缺失于 CGGA、GPL96 与 GPL8542（GSE83300 用六基因模型）；Table S1 provenance 补 GSE16011/DepMap/CPTAC/GSE236253，Fig2 改 153 例；Fig3D 标题与全文措辞改为 100 次 subsampling（非 bootstrap）；`12b_external_calibration.R` 的输出列改名 `cox_coefficient_lnHR_per_SD`（manifests/报告同步）；GSE4290 基因数统一 23,520；讨论中的 0.78–1.24→1.02–1.24、1.52→1.51、0.73→0.74 已核对；新增 `scripts/75_fix_manuscript_round3.py`、`scripts/76_fix_fig3d.R`。一致性检查仍 **157/157 通过**，Excel 136/136 映射。
- 旧的 `Supplementary_Tables_S1-S24.xlsx`、`Main_Figures_1-8_vector.pdf`、`Supplementary_Figures_S1-S9_vector.pdf` 已移入 `results/archive/old_versions/`，不再作为当前版本。


一句话：**这里是全部工作文件的家。所有操作都在这个文件夹里进行，不要挪动里面的东西。**

- 配套文档：[Glioma中铁死亡分析方案.docx](./Glioma中铁死亡分析方案.docx)（做什么、为什么）／[Glioma中铁死亡分析执行手册.docx](./Glioma中铁死亡分析执行手册.docx)（怎么做，照着抄）
- 运行环境：macOS + R 4.6.2 + RStudio（已装在本机）

## 2026-12-15 审稿修订交付摘要（v2）

本轮按审稿意见补齐/更正：
1. **五套外部队列按冻结系数验证**：CGGA325/693、GSE13041、GSE16011 用 5 基因模型；GSE83300 用 6 基因模型；训练集 bootstrap optimism 改为 1000 次（0.854，替代旧值）；nested CV 增加 5-fold×10 与 10-fold×10（0.848/0.850）。训练集去掉列线图（不可移植的固定切点），主图 Fig4 现为 A 风险三联/B KM/C ROC/D PH 敏感性/E 校准。
2. **GSE16011 生存验证**：从 Gravendeel et al. 2009 补充表 PDF 解析生存，n=271（238 事件），C=0.709，HR/SD=1.54；4 例无生存时间与 1 例 0 月随访（database number 406，GSM405378）在主分析排除；将该患者按 0.12 月保留的敏感性分析 n=272/239、C=0.707、HR/SD=1.55。加入主验证表与 Fig5A/S5C/S5K。
3. **校准与绝对风险**：同时报告原始训练 H0 与队列重校准后的 O/E/斜率；12/36/60 月校准与 36 月 IPCW DCA 进入 Fig5G/S5I–K；原文警告绝对风险不可跨平台直接转移。
4. **单细胞恶性注释验证**：inferCNV 的 CNV burden 支持 marker 注释（恶性 vs 非恶性 AUC 0.900，排除神经元）；加入 Fig7F 与 Table S7；HOTAIR 检出率仅 3.06%，正文用检出率/检出比例而非仅丰度份额。
5. **免疫浸润敏感性**：ssGSEA 与肿瘤纯度/纯度估计相关（rho 0.33–0.43），校正/分层后风险效应仍显著；加入 purity sensitivity 表（Table S6）。
6. **药物预测去列线图**：列线图移除；药敏保留 198 药、替莫唑胺阴性对照并标注预测属性；药物靶点仅作假设生成。
7. **WGCNA 模块命名**：按 GO-BP 富集命名为 Blue (ECM/angiogenic)、Brown (cell-cycle/mitosis)、Turquoise (neuronal/synaptic)、Grey (unassigned)，仍保留颜色为 WGCNA 任意标识；图、表、正文、Excel 与之前版本同步。
8. **所有箱线图/小提琴图统一 P 值标注**：* P<0.05, ** P<0.01, *** P<0.001, ns；检验方法见 Methods 图注（ssGSEA 为校正年龄/性别/分级线性模型，MCP/xCell 为 BH 校正 Wilcoxon，药敏 BH Wilcoxon，扰动 BH paired t）。
9. **新增脚本**：`scripts/42_gse16011_survival.py`、`scripts/42b_prep_gse16011.R`、`scripts/43_bootstrap_optimism.R`、`scripts/43b_nested_cv_10fold.R`、`scripts/44_scRNA_cnv_annotation.R`、`scripts/45_immune_purity_sensitivity.R`、`scripts/46_cnv_panel_vector.R`；更新 `scripts/40_replot_panels.R`、`scripts/41_wgcna_relabel.R`、`scripts/27_compose_vector_figures.py`、`scripts/29_assemble_supp_figures.py`、`scripts/32_build_excel.py`。
10. **交付文件**：`论文完整投稿稿.docx`（审稿修订版，含完整 Methods/Results/Figure legends/Table 1–3，五队列验证）、`论文Methods与Results草稿.docx`、`论文Introduction与Discussion草稿.docx`、`Supplementary_Tables_S1-S27.xlsx`（136 个 CSV 全部映射，含 Contents/说明；其中 S1 含 `numbers_manifest.csv` 与 `numbers_consistency_report.csv`）、`results/figures_main_vector/Main_Figures_1-9_vector.pdf`、`results/figures_supp_vector/Supplementary_Figures_S1-S10_vector.pdf`、图件 PNG 预览在 `results/figures_main/` 与 `results/figures/`。

> 当前 GSE16011 解析细节：`scripts/42_gse16011_survival.py` 从 `data/raw/GSE16011_supp_tables.pdf` 提取；该 PDF 文本层有重复字（如 "5555"、"619619"）与 "Ͳ" 连字符，已用解析修复/别名表处理（55/619/285）；最终以脚本生成的 `results/tables/GSE16011_clinical_analysis.csv` 为准（271 例，238 事件）。论文中署为 Gravendeel et al., Cancer Research 2009 补充表。

**2026-12-16 数字一致性审计（v2.1）**：以 `results/tables/numbers_manifest.csv`（180 行，记录 value/display/source_file/generated_by）为唯一数字来源；`scripts/50_check_numbers_consistency.py` 扫描三份 Word 文档、Excel 与 README 的必含/禁含字符串，结果存 `results/tables/numbers_consistency_report.csv` 与 `results/logs/numbers_consistency.log`。新增/更新：`scripts/43c_gse16011_zero_time.R`（GSE16011 0 月样本敏感性：271/238 C=0.709 → 272/239 C=0.707，HR/SD 1.55）、`scripts/48_export_model_metrics.R`（`model_metrics.csv`）、`scripts/49_build_numbers_manifest.py`。当前所有交付物已按上述结果重建。

## 怎么开始（每次开工都先做这三件事）

1. 双击 `文章1.Rproj` 打开 RStudio 项目（这样工作目录自动正确）。
2. 打开 `scripts/00_check_env.R`，全选运行（Cmd+A → Cmd+Return），看到 **环境就绪 ✅** 才有下一步。
3. 按下面的顺序，一次只跑一个脚本，跑完看输出再往下。

## 脚本顺序与当前状态

| 顺序 | 脚本 | 干什么 | 预计耗时 | 状态 |
|---|---|---|---|---|
| 1 | `scripts/00_install_packages.R` | 一次性装齐 45 个 R 包（装在项目 Rlibs/ 里，无需管理员权限） | 已完成 | ✅ 完成 |
| 2 | `scripts/00_check_env.R` | 体检，确认环境可用 | 10 秒 | ✅ 通过（缺失 0） |
| 3 | `scripts/01_download_geo.R` | 下载 5 个 GEO 芯片队列 | 10–30 分钟 | ✅ 完成 |
| 3b | `scripts/01b_verify_downloads.R` | 核对每个文件真实样本数 | 3 分钟 | ✅ 完成 |
| 3c | `scripts/02b_make_pheno.R` | 生成 GSE4290 分组/分级表 | 1 分钟 | ✅ 完成（77/45/31/23/4 与方案一致） |
| 4 | `scripts/02_qc_chip.R` | 探针注释 + 质控图 | 2 分钟 | ✅ 完成（23520 基因 × 180 样本） |
| 5 | `scripts/03_deg_limma.R` | 差异表达 + 火山图 + 热图 | 2 分钟 | ✅ 完成（2649 个 DEG） |
| 6 | `scripts/04_enrich.R` | GO / KEGG 富集 | 3 分钟 | ✅ 完成（GO BP 415 条、KEGG 31 条） |
| 6b | `scripts/04b_volcano_replication.R` | 两个复核队列的火山图 + logFC 一致性散点 | 5 秒 | ✅ 完成（r=0.93 / 0.91） |
| 7 | `scripts/05_deg_rnaseq.R` | GSE147352 RNA-seq 差异（GBM vs 正常） | 3 分钟 | ✅ 完成（8650 个 DEG，符号化后） |
| 8 | `scripts/06_intersect.R` | 两队列稳健 DEG | 1 分钟 | ✅ 完成（交集 1937，方向一致 99.8%） |
| 9 | `scripts/07_replicate_GSE50161.R` | 第三队列复核 | 1 分钟 | ✅ 完成（一致率 98.3%，高置信 DEG 1626） |
| 10 | `scripts/08_wgcna.R` | WGCNA 共表达网络 | 40 秒 | ✅ 完成（β=5，4 模块，hub 221，严格档） |
| 11 | `scripts/09_three_intersect.R` | 候选基因三交集 | 20 秒 | ✅ 完成（主候选 41，核心候选 7） |
| 12 | `scripts/08b_prep_tcga.R` | 组装 TCGA 训练集 | 2 分钟 | ✅ 完成（658 例：GBM 147 + LGG 511，事件 238） |
| 13 | `scripts/10_ml_screen.R` | 四算法 + bootstrap 筛选核心基因 | 1 分钟 | ✅ 完成（41→7 个核心基因） |
| 14 | `scripts/11_cox_model.R` | Cox 建模、KM、ROC、列线图、校准 | 10 秒 | ✅ 完成（C-index 0.857，AUC 0.90/0.94/0.87） |
| 14b | `scripts/11b_ph_sensitivity.R` | PH 敏感性分析（分段 HR、时间依赖 HR、RMST、landmark、分层 Cox） | 10 秒 | ✅ 完成（早期强、60 月后不显著；RMST 显著） |
| 15 | `scripts/12a_prep_validation.R` | 整理 5 个外部验证队列（含 GSE16011） | 30 秒 | ✅ 完成（CGGA325 222 / CGGA693 404 / GSE13041 191 / GSE83300 50 / GSE16011 271；0 月敏感性 272） |
| 16 | `scripts/12_validation.R` | 外部队列套模型验证 | 5 秒 | ✅ 完成（C-index 0.753 / 0.717 / 0.548 / 0.628 / 0.709） |
| 17 | `scripts/13_clinical_independence.R` | 临床独立性与亚组分析 | 10 秒 | ✅ 完成（多因素 HR 3.03，独立于年龄与分级） |
| 18 | `scripts/14_immune.R` | 免疫浸润 + 免疫检查点 | 10 秒 | ✅ 完成（检查点显著升高，浸润差异小） |
| 19 | `scripts/15_scRNA.R` | 单细胞定位 GSE84465 | 2 分钟 | ✅ 完成（3542 细胞，恶性 42.4%） |
| 19b | `scripts/15b_scRNA_malignant.R` | 恶性细胞内部复核 | 30 秒 | ✅ 完成（rho=0.486；排除核心基因后 0.445） |
| 17c | `scripts/11c_cgga_molecular.R` | CGGA IDH/1p19q/MGMT 校正与分层 | 10 秒 | ✅ 完成（校正后 HR 2.61，仍独立） |
| 17f | `scripts/18_pathway_risk.R` | Hallmark ssGSEA 与风险分相关（TCGA+CGGA_693） | 约 1 分钟 | ✅ 完成（45/50 通路方向一致） |
| 17e | `scripts/11d_tcga_molecular.R` | TCGA IDH/1p19q 校正与分层（cBioPortal 亚型） | 10 秒 | ✅ 完成（校正后 HR 2.06，仍独立） |
| 17d | `scripts/12b_external_calibration.R` | CGGA 外部校准曲线 + IPCW DCA | 10 秒 | ✅ 完成（36 月 O/E 1.15；斜率 0.73/0.59） |
| 20 | `scripts/16_drug.R` | 药敏预测 oncoPredict + GDSC2 | 25 分钟 | ✅ 完成（198 药，160 个差异显著） |
| 21 | `scripts/17_perturb.R` | M11 铁死亡扰动验证（3 个数据集） | 1 分钟 | ✅ 完成（扰动起效；核心基因响应异质） |
| 22 | `scripts/19_immune_validation.R` | 免疫交叉验证（MCP-counter + xCell） | 2 分钟 | ✅ 完成（髓系/间质稳健升高；T 细胞方向算法依赖） |
| 23 | `scripts/20_benchmark.R` | 增量 C-index benchmark + FerrDb 活性对照 | 1 分钟 | ✅ 完成（ΔC 0.007–0.030，LRT 显著） |
| 24 | `scripts/21a_fetch_neftel_scp.py` | 从 Broad SCP393 取 Neftel 单细胞表达与作者细胞注释 | 2 分钟 | ✅ 完成（522 FerrDb + 7 核心基因 × 7930 细胞） |
| 25 | `scripts/21_scRNA_neftel.R` | 独立单细胞验证（GSE131928） | 30 秒 | ✅ 完成（CAPG 巨噬 / HOTAIR 恶性；恶性细胞内 rho=0.246） |
| 26 | `scripts/22_drug_target.R` | 药物靶点富集（DGIdb + Enrichr）与候选药靶点表达方向 | 2 分钟 | ✅ 完成（DGIdb 直接互作 + 11468 行富集 + 靶点 logFC 对齐） |
| 27 | `scripts/22b_drug_target_relabel.R` | DGIdb 药名别名映射回输入药并合并靶点、背景校正 Fisher | 10 秒 | ✅ 完成（16 种药；GEMCITABINE 71/97 上调，q=0.0013） |
| 28 | `scripts/23_cellchat.R` | CellChat 细胞通讯（GSE84465，6 群） | 15–20 分钟（nboot=100） | ✅ 完成（1711 显著 LR、93 通路；Top PTN/PSAP/CypA） |
| 29 | `scripts/23b_cellchat_posthoc.R` | 补算网络中心性、修正通路信息流、重画信号角色图 | <1 分钟 | ✅ 完成（core 基因仅 GLS2 出现在显著 LR） |
| 30 | `scripts/24_cellchat_ferro_group.R` | 按铁死亡评分高/低分组（按类型分层等量抽样 1425/1425）跑 CellChat | 2 分钟 | ✅ 完成（High 1481 LR/89 通路 vs Low 849/72） |
| 31 | `scripts/24b_cellchat_ferro_posthoc.R` | 高低组通路/LR 差异、差分网络、合并热图与信息流 | 1 分钟 | ✅ 完成（PTN/LAMININ/COLLAGEN/PSAP/SPP1 差异最大） |
| 32 | `scripts/08b_wgcna_hub_plot.R` | 画 WGCNA 前 25 个 hub 基因 kME/GS 图（拼版 Fig3D 素材） | 2 秒 | ✅ 完成（`WGCNA_hub_top.png`） |
| 33 | `scripts/25_assemble_main_figures.py` | 拼接早期 Fig1–Fig11 PNG 预览主图（Pillow，A–D 面板） | 20 秒 | ✅ 完成（`results/figures_main/`，保留追溯） |
| 34 | `scripts/26_vector_wrapper.R` | 拦截 png/ggsave/pheatmap，将面板批量输出为矢量 PDF 到 results/figures_vector/ | 随批处理 | ✅ 完成（89 个面板 PDF + 8 个 label PDF） |
| 35 | `scripts/26_extra_vector_panels.R` | 补充 workflow、LASSO、重要性、bootstrap、votes、药敏等矢量面板 | 约 3 分钟 | ✅ 完成 |
| 36 | `scripts/27_compose_vector_figures.py` | 按 8 个 Results 将面板拼版为 Fig1–Fig9 矢量 PDF 及合并版 | 2 秒 | ✅ 完成（`results/figures_main_vector/`） |
| 37 | `scripts/10_ml_screen.R` / `12_validation.R` / `06_intersect.R` | 重跑修复中文标签/图例/拼版问题 | 约 15 分钟 | ✅ 完成（ML 图与 KM 标题为英文，Venn 标签不重叠） |
| 38 | `scripts/40_replot_panels.R` | 重绘 WGCNA/免疫/药敏/扰动/单细胞面板：可读模块名 + 统一 P 值星号 | 1–2 分钟 | ✅ 完成（PNG + 矢量 PDF） |
| 39 | `scripts/27_compose_vector_figures.py` / `scripts/29_assemble_supp_figures.py` | 自然尺寸统一缩放拼版（宽 960 pt） | 1–3 分钟 | ✅ 完成（主图 8 + 补充图 9 组） |

## 目录约定

```
文章1/
├── 文章1.Rproj              双击进入项目
├── data/
│   ├── raw/                 原始下载文件，只读，永远不要改
│   ├── processed/           清洗后的矩阵（RDS）
│   └── metadata/            临床表、基因集
├── scripts/                 全部 R 脚本，按编号顺序运行
├── results/
│   ├── tables/              结果表格（CSV）
│   ├── figures/             图片（PNG，300 dpi）
│   ├── models/              模型对象（RDS）
│   └── logs/                运行日志、包版本、体检报告
└── docs/                    笔记、草稿、文献
```

## 卡住了怎么办

把下面三样东西一起发给我，我基本能立刻定位：

1. **Console 里红色的报错**（从 `Error` 那行开始，往下复制到最后一行，别只发第一行）。
2. 你运行的是哪个脚本、第几段。
3. `sessionInfo()` 的输出（或者什么都不带，先发报错）。

> 提醒：报错是流程的一部分，不是你的错。90% 的新手报错都出现在“装包没过、路径不对、数据没下全”这三类上，都有现成解法。

## 数据到手情况（2026-12-14 核对，详见 results/logs/data_inventory.csv）

| 数据 | 实际维度 | 生存数据 | 用途 |
|---|---|---|---|
| GSE4290 | 54613 探针 × 180 样本（GPL570） | 无（有组织学分级） | 差异表达 + WGCNA 主队列 |
| GSE50161 | 21050 探针 × 130 样本（GPL570） | 无 | 差异表达复核（取 34 GBM vs 13 正常） |
| GSE16011 | 17527 探针 × 284 样本（GPL8542） | **有**：从 Gravendeel et al. 2009 补充表 PDF 解析（271 例有生存时间，238 事件；4 例无生存时间、1 例 0 月随访 406；0 月按 0.12 月保留的敏感性分析 272/239，C-index 0.707；GBM/LGG 混合） | 表达/分级验证 + 第 5 个外部生存验证队列（5 基因评分，C-index 0.709） |
| GSE13041 | 22283 探针 × **191** 样本（GPL96） | 有：tts(days) + vital status | 生存外部验证 |
| GSE83300 | 41093 探针 × 50 样本（GPL6480） | 有：OS(months) + 事件 | 生存外部验证（GBM 亚组） |
| TCGA GBM | 20530 基因 × 172 样本（Xena HiSeqV2） | 有：vital_status + days_to_death/followup | 训练集（与 LGG 合并） |
| TCGA LGG | 20530 基因 × 530 样本 | 同上（530 行临床表） | 训练集 |
| CGGA mRNAseq_325 | 24326 基因 × 325 样本（FPKM） | 有：OS + Censor | 外部验证（中国人群） |
| CGGA mRNAseq_693 | 23987 基因 × 693 样本（FPKM） | 有：OS + Censor | 外部验证（最大队列） |
| GSE147352 | 53731 基因 × 118 样本（DESeq 标准化 counts） | 无 | RNA-seq 差异验证 |
| FerrDb 基因集 | 564 个唯一基因（264 driver / 238 suppressor / 9 marker / 110 未分类） | — | 铁死亡基因集 |

## 建模结果（2026-12-14 实跑，数字可直接引用）

**核心基因（7 个，四算法 + 100 次 bootstrap 收敛）**：KIF20A、TIMP1、CAPG、HOTAIR、STEAP3、GALNT14、GLS2

| 基因 | β | HR (95% CI) | P | logFC（芯片） | FerrDb 角色 |
|---|---|---|---|---|---|
| KIF20A | 0.725 | 2.06 (1.66–2.57) | 1.3e-10 | +1.19 | driver |
| TIMP1 | 0.395 | 1.48 (1.18–1.86) | 6.6e-4 | +1.27 | driver |
| CAPG | 0.457 | 1.58 (1.26–1.97) | 5.7e-5 | +1.06 | 未分类 |
| HOTAIR | 0.236 | 1.27 (1.10–1.46) | 1.1e-3 | +1.15 | driver |
| GALNT14 | −0.400 | 0.67 (0.57–0.78) | 5.6e-7 | −1.99 | suppressor |
| GLS2 | 0.381 | 1.46 (1.23–1.74) | 1.1e-5 | −2.73 | driver |
| STEAP3 | （stepAIC 剔除） | — | — | +1.32 | unclassified |

> GLS2 的 β 为正但 logFC 为负：它在本模型里是相对其他基因的调整后效应（多因素里方向翻转常见），
> 论文中必须写成"在调整其他核心基因后"，不能写成"GLS2 高表达预后差"。

**训练集性能（TCGA，n=658，事件 238）**：C-index 0.857（1000 次 bootstrap optimism-corrected 0.854；nested CV 5-fold×10 0.848、10-fold×10 0.850）；time-ROC AUC 12/36/60 月 = 0.899/0.936/0.873；log-rank P < 1e-16；高低风险组 329 : 329。

**外部验证**：

| 队列 | n | 事件 | C-index | HR/SD (95% CI) | log-rank P |
|---|---|---|---|---|---|
| CGGA_325 | 222 | 138 | **0.753** | 2.09 (1.81–2.43) | <0.001 |
| CGGA_693 | 404 | 209 | **0.717** | 1.81 (1.62–2.02) | <0.001 |
| GSE13041 | 191 | 176 | 0.548 | 1.23 (1.08–1.41) | 0.003 |
| GSE83300 | 50 | 39 | 0.628 | 1.44 (1.07–1.93) | 0.034 |
| GSE16011 | 271 | 238 | 0.709 | 1.54 (1.39–1.70) | <0.001 |

> 注：2026-12-15 审稿修订后统一口径。CGGA325/693、GSE13041、GSE16011 缺 HOTAIR，使用冻结的 5 基因评分（cutoff -0.3499）；GSE83300 仍用 6 基因 cutoff -0.4747。主分析为各队列内标准化（与训练集相对排序一致）；严格按训练集均值/标准差标准化时 C-index 分别为 0.767/0.679/0.546/0.619/0.722。外部校准仅在 CGGA 后期接近 1；GSE13041/GSE83300/GSE16011 的原始 H0 校准斜率 0.21–0.43，经队列拦截重校准后 O/E 0.78–1.24，绝对风险需逐队列重校准。

- **GSE13041 判别力接近随机（0.548）**，但 HR 仍显著。原因是该队列 191 例几乎全是 GBM、随访极短（中位 12.8 个月），
  而核心基因主要是"增殖/分级"相关，在 GBM 内部区分度天然弱。论文里应作为"GBM 亚组效能有限"如实讨论，
  不能调参"修好"。
- CGGA 两个队列缺 HOTAIR（RSEM 基因表里没有该 lncRNA），实际用 5 个基因打分（模型 6 个基因缺 HOTAIR 一项），需在方法里注明。

## 模型定位（已定稿口径）

本评分定位为 **泛胶质瘤（以 LGG 为主）的预后分层 / 研究性工具**，不是 GBM 专用预后模型。
- 支持：LGG 亚组 C-index 0.836，全队列多因素 HR 3.03（2.01–4.59）。
- 边界：GBM 亚组 C-index 0.614，GBM 为主的 GSE13041 仅 0.548；GBM 内部结果只作探索性报告，并在 Limitations 写明。
- 论文表述：pan-glioma risk stratification，不写成 GBM prognostic model。

## PH 敏感性分析（11b，2026-12-14 实跑）

触发：6 基因 Cox 模型全局 Schoenfeld 检验 P=1.34e-4（KIF20A P=0.022、TIMP1 P=2.25e-5 驱动；多因素模型含分级等全局 P=2.02e-4）。脚本 `scripts/11b_ph_sensitivity.R`，结果 `results/tables/ph_sensitivity.csv`，图 `results/figures/PH_sensitivity.png`。

| 分析 | 结果 |
|---|---|
| 分段 HR（每 SD，独立基线） | 0–24 月 5.91 (4.63–7.55)；24–60 月 3.86 (2.81–5.30)；>60 月 1.29 (0.59–2.85)，P=0.52 |
| 时间依赖 HR(t) | 12 月 5.31；36 月 3.80；60 月 3.24（均 P<0.001） |
| RMST 差（High−Low，bootstrap 2000 次） | 12 月 −1.55（−1.92, −1.22）；24 月 −6.78（−7.69, −5.82）；36 月 −13.99（−15.54, −12.44）；60 月 −28.44（−31.51, −25.25）月 |
| 12 / 24 月 landmark（多因素） | HR 2.56 (1.64–4.01)，P=3.96e-5；HR 1.59 (0.93–2.70)，P=0.088 |
| 按 WHO 分级分层 | HR 3.59 (2.40–5.37)，P=5.4e-10 |
| 按队列分层 | HR 4.58 (3.17–6.64)，P=7.5e-16 |

结论：效应随时间衰减（早期强、60 月后不显著）正是 PH 违背的来源；但方向一致，12 月 landmark、按分级/队列分层后仍显著，RMST 差异显著。写作口径：HR 只作平均/早期效应，KM、时间依赖 ROC、C-index 与 RMST 为主证据；>60 月不再宣称预测差异。n=658（多因素完整病例 657）。

## M8 结果（2026-12-14 实跑）

**临床独立性（n=658）**：多因素 Cox（风险评分 + 年龄 + 性别 + 分级）

| 变量 | HR (95% CI) | P |
|---|---|---|
| 风险评分（高 vs 低） | **3.03 (2.01–4.59)** | 1.5e-7 |
| 年龄（每 10 岁） | 1.45 (1.30–1.61) | 2.2e-11 |
| 性别（男 vs 女） | 1.10 (0.84–1.43) | 0.50 |
| 分级 III vs II | 1.84 (1.19–2.84) | 0.006 |
| 分级 IV vs II | 5.24 (3.15–8.74) | 2.0e-10 |

> 队列（GBM/LGG）与分级 IV 完全共线（GBM 恒为 IV 级），入模会 NA，因此多因素只放分级。

**亚组（各自队列内中位数分组，避免训练集切点在 GBM 里失效）**

| 亚组 | n | 事件 | C-index | HR (95% CI) | log-rank P |
|---|---|---|---|---|---|
| 全部 | 658 | 238 | 0.857 | 7.71 (5.53–10.76) | <1e-16 |
| GBM | 147 | 113 | **0.614** | 1.79 (1.23–2.60) | 0.0025 |
| LGG | 511 | 125 | **0.836** | 4.19 (2.72–6.46) | 8.7e-11 |
| II 级 | 246 | 37 | 0.757 | 2.06 (1.04–4.08) | 0.039 |
| III 级 | 264 | 88 | 0.810 | 3.90 (2.42–6.29) | 2.4e-8 |
| IV 级 | 147 | 113 | 0.614 | 1.79 (1.23–2.60) | 0.0025 |
| ≤50 岁 | 387 | 90 | 0.846 | 3.56 (2.14–5.91) | 9.5e-7 |
| >50 岁 | 271 | 148 | 0.745 | 5.01 (3.43–7.30) | 5.8e-17 |

**免疫微环境（ssGSEA，13 个细胞群，60 个标志基因；校正分级/年龄/性别后）**

| 细胞群 | 高−低（校正 β） | P_adj |
|---|---|---|
| Treg | −0.053 | 2.8e-16 |
| CD4+ T | +0.035 | 5.3e-11 |
| CD8+ T | +0.039 | 2.3e-9 |
| Fibroblast | +0.039 | 1.2e-7 |
| Dendritic cell | −0.027 | 1.8e-6 |
| Endothelial | −0.023 | 2.5e-5 |

**免疫检查点**：高风险组 PDCD1 +1.34、CD274 +1.24、PDCD1LG2 +1.96、IDO1 +2.13、CTLA4 +0.93、HAVCR2 +1.06、LAG3 +0.51（均 P_adj<0.01）；TIGIT 与 SIGLEC15 校正后不显著。

> 解读边界：浸润差异的效应量很小（ssGSEA Δ≈0.03–0.05），统计显著主要来自 n=658；
> 检查点升高与 CD8+ T 略升同时出现，更像"炎症但耗竭"而非"免疫荒漠"。论文里建议写"趋势"，
> 并用 CIBERSORTx/TIDE 结果做交叉验证（输入矩阵已导出：`results/tables/CIBERSORTx_input.txt`，20530 基因 × 658 样本）。

**三个差异队列的分工与一致性（2026-12-14 补跑）**

| 队列 | 平台 | 样本 | 显著 DEG | 与 GSE4290 的 logFC 相关 |
|---|---|---|---|---|
| GSE4290（发现集） | 芯片 GPL570 | 153 瘤 vs 23 正常 | 2649 | — |
| GSE147352（复核方向） | RNA-seq | 103 瘤 vs 15 正常 | 11656 | **r = 0.93**（n=1937） |
| GSE50161（第三方复核） | 芯片 GPL570 | 34 GBM vs 13 正常 | 4410 | **r = 0.91**，方向一致率 98.3% |

图：`results/figures/DEG_volcano_GSE147352.png`、`DEG_volcano_GSE50161.png`、`DEG_logFC_concordance.png`、`DEG_logFC_GSE50161.png`

> 注意：RNA-seq 的 log2FC 系统性地比芯片大（斜率 >1），所以跨平台只能用"方向"作判据，不能直接比倍数。

## M10 结果（2026-12-14 实跑，GSE84465 / Darmanis 2017）

- 矩阵 23465 基因 × 3589 细胞 → QC 后 **3542 细胞 × 20809 基因**（nFeature 200–6000、MT<10%）
- 18 个簇，按簇标志基因打分注释：**Myeloid 1831（51.7%）、Malignant 1503（42.4%）、Oligodendrocyte 80、Astrocyte 65、Pericyte 47、Neuron 16**
- 7 个核心基因在单细胞中**全部可检出**；478 个 FerrDb 基因可检出
- 铁死亡评分（FerrDb 基因集）：Myeloid 0.0904 > Pericyte 0.0899 > Astrocyte 0.0883 > Malignant 0.0774 > Oligo 0.0722 > Neuron 0.0591
- **关键发现（改变了论文口径）**：7 个基因的来源并不一致——
  - HOTAIR 99.8%、STEAP3 65.7% 来自恶性细胞（真正的肿瘤细胞信号）
  - CAPG 79.3% 来自髓系、TIMP1 76.1% 来自周细胞（免疫/间质信号）
  - 因此 bulk 评分里确实混着免疫成分，这解释了 M8 里"检查点升高"的关联
- **但评分在肿瘤细胞内部依然成立**：恶性细胞中核心基因得分与铁死亡评分 Spearman **rho = 0.486**（P<2e-16），Core-high 组铁死亡评分 0.092 vs Core-low 0.063

图：`scRNA_UMAP_celltype.png`、`scRNA_dotplot_core.png`、`scRNA_ferroptosis_by_celltype.png`、`scRNA_malignant_core_vs_ferroptosis.png`、`scRNA_ferroptosis_umap.png`

> 论文写法：核心基因具有"肿瘤细胞 + 髓系"双重来源，但评分与肿瘤细胞铁死亡程序仍显著相关——这比笼统写"在恶性细胞高表达"更可信。

## 独立单细胞验证（GSE131928 / Neftel，2026-12-15 实跑）

**下载方式说明**：GEO 原始 GSE131928_RAW.tar 共 638 MB，NCBI 单线程约 200 KB/s，8 段并行也因 curl 退出码 18（partial file）失败，已彻底放弃；改用 Broad Single Cell Portal（SCP393）公开 API 按需取 522 个 FerrDb 基因 + 7 个核心基因（`scripts/21a_fetch_neftel_scp.py`），避免下载两个 300+ MB 的 TPM 矩阵。

- 数据：Neftel et al. 2019（Cell），GSE131928 / SCP393，28 例成人/儿童 IDH-wt GBM，**7930 细胞**；作者注释 4 类：Malignant 6863（86.5%）、Macrophage 754（9.5%）、Oligodendrocyte 219（2.8%）、T-cell 94（1.2%）
- 核心基因按每细胞平均表达判定的最高细胞类（括号内为该类均值/检出率）：
  - HOTAIR → Malignant（0.252，8.0%）——与 GSE84465 一致
  - KIF20A → Malignant（0.278，8.9%）；CAPG → Macrophage（4.78，82%）——与 GSE84465 的 CAPG 髓系一致
  - TIMP1 → Malignant（3.20，62.6%）略高于 Macrophage（2.13，45%）——**与 GSE84465（周细胞 76%）不一致**
  - STEAP3 → Macrophage（0.93，30.9%）略高于 Malignant（0.60，21.3%）——**与 GSE84465（恶性 65.7%）不一致**
  - GALNT14、GLS2 → 均以恶性细胞为主但检出率很低（2.2%、18.8%）
- 铁死亡评分（515 个 FerrDb 基因、剔除核心基因后的基因内 z 均值）：Malignant +0.010 > Macrophage −0.051（P=1.18e-41）> Oligodendrocyte −0.057（P=5.55e-22）> T-cell −0.195（P=5.45e-48）
- 恶性细胞内部（n=6863）：7 基因 core score 与铁死亡评分 **Spearman rho=0.246（P=1.88e-95）**，含核心基因时 rho=0.285（P=5.23e-128）；中位数分组 Core-high 0.0309 vs Core-low −0.0108（Wilcoxon P=1.58e-52）——方向与 GSE84465（rho=0.486）一致、幅度更小
- 结论口径：独立队列支持「HOTAIR 恶性、CAPG 巨噬、恶性细胞内 core-铁死亡正相关」；**TIMP1/STEAP3 的细胞来源跨队列不稳定，必须写情境依赖**；GSE131928 只有 4 个粗类别且只取了 522 个基因，不能重聚类/校正，结论仍为定位/提示级
- 文件：`results/tables/neftel_core_by_celltype.csv`（含 mean/median/pct/rel_mean/top_by_mean）、`neftel_core_share_by_celltype.csv`、`neftel_ferroptosis_by_celltype.csv`、`neftel_malignant_correlation.csv`；`data/processed/neftel_cells.csv`、`neftel_expr_selected.csv.gz`、`neftel_cells_scores.rds`；图 `Neftel_celltype_tsne.png`、`Neftel_dotplot_core.png`、`Neftel_core_share.png`、`Neftel_ferroptosis_by_celltype.png`、`Neftel_malignant_core_vs_ferroptosis.png`；日志 `results/logs/neftel_scRNA.log`

## M12 结果（2026-12-14 实跑，oncoPredict 1.3.1 + GDSC2）

训练集 GDSC2：17419 基因 × 805 细胞系 × 198 种药（ln IC50），ridge 回归逐药建模，投到 TCGA 658 例。

- **160/198 种药的预测 IC50 在高低风险组间有差异（BH P<0.05）**；其中 72 种"高风险更敏感"、88 种"高风险更耐药"（全 198 种药的方向计数为 95/103）
- **阴性对照成立**：Temozolomide 组间几乎无差异（Δ=0.003，P_adj=0.51）——说明预测不是"全都显著"

**高风险更敏感（Δ 为负，候选用药方向）**

| 药物 | Δ ln(IC50) | P_adj | 靶点/类别 |
|---|---|---|---|
| AZD5582 | −0.84 | 8.7e-36 | IAP 拮抗剂 |
| Dasatinib | −0.77 | 1.3e-29 | Src/多激酶 |
| 5-Fluorouracil | −0.59 | 1.1e-20 | 抗代谢 |
| Gemcitabine | −0.57 | 3.5e-13 | 核苷类似物 |
| PD0325901 | −0.44 | 1.1e-19 | MEK |
| AZD8055 | −0.27 | 2.5e-44 | mTOR |
| KU-55933 | −0.27 | 6.0e-39 | ATM |
| ZM447439 | −0.21 | 3.3e-32 | Aurora |
| XAV939 | −0.19 | 4.0e-28 | Wnt/端锚聚合酶 |

**高风险更耐药**

| 药物 | Δ ln(IC50) | P_adj |
|---|---|---|
| Daporinad | +0.72 | ~0 |
| NVP-ADW742（IGF1R） | +0.70 | ~0 |
| Linsitinib（IGF1R） | +0.62 | ~0 |
| Navitoclax（BCL2） | +0.44 | 1.3e-15 |
| Vorinostat（HDAC） | +0.43 | ~0 |
| Paclitaxel / Vincristine | +0.30 / +0.25 | 8.6e-9 / 1.7e-5 |
| Gefitinib（EGFR） | +0.16 | ~0 |

> 效应量提醒：Δ 约为 0.3–1.0 个 ln 单位，而这些药预测 IC50 的个体间 SD 为 0.26–0.86，属"中等效应"，不是天壤之别。
> 论文只能写"候选药物提示 / 计算预测"，并注明需细胞实验验证；不要写"敏感/耐药"。

输出：`results/tables/drug_IC50_predicted.csv`（658 × 198）、`drug_risk_diff.csv`；图 `Drug_high_sensitive.png`、`Drug_high_resistant.png`、`Drug_delta_bar.png`

## Hallmark 通路与风险分相关（18，2026-12-14 实跑）

脚本 `scripts/18_pathway_risk.R`；表 `results/tables/pathway_risk_correlation.csv`（每队列 50 行）、`pathway_risk_correlation_wide.csv`；图 `results/figures/Pathway_risk_lollipop.png`、`Pathway_risk_scatter.png`；日志 `results/logs/pathway_risk.log`；中间矩阵 `data/processed/ssgsea_hallmark_TCGA.rds`、`ssgsea_hallmark_CGGA693.rds`。

方法：ssGSEA（GSVA 3.0.5，MSigDB Hallmark 50 条，msigdbr 26.2）在 TCGA 658 例与 CGGA_693 404 例分别计算；与风险分做 Spearman 相关并 BH 校正。

- TCGA 正相关最强（rho，P_adj）：ANGIOGENESIS 0.795（5.0e-143）、COAGULATION 0.794（1.3e-142）、EPITHELIAL_MESENCHYMAL_TRANSITION 0.791（9.4e-141）、APOPTOSIS 0.783（2.2e-136）、MTORC1_SIGNALING 0.775（4.0e-132）、ESTROGEN_RESPONSE_LATE 0.751、GLYCOLYSIS 0.744（6.5e-116）、COMPLEMENT 0.706、PI3K_AKT_MTOR_SIGNALING 0.700、HYPOXIA 0.681（3.4e-90）。
- 负相关最强：HEDGEHOG_SIGNALING −0.503（2.5e-43）、WNT_BETA_CATENIN_SIGNALING −0.467（8.4e-37）、PANCREAS_BETA_CELLS −0.343、KRAS_SIGNALING_DN −0.312。
- CGGA_693 与 TCGA 的 50 条通路方向一致率 90%（45/50）。

口径：通路相关是横断面关联，不能推因果，也不能说由 7 基因驱动；写讨论时与铁死亡机制证据（FerrDb、GSE243848）分开陈述。

## 分子标志物校正（11c，2026-12-14 实跑，CGGA）

脚本 `scripts/11c_cgga_molecular.R`；结果 `results/tables/cgga_molecular_association.csv`、`cgga_molecular_cox.csv`、`cgga_molecular_subgroups.csv`；图 `results/figures/Cgga_risk_by_marker.png`、`Cgga_molecular_forest.png`、`Cgga_subgroup_forest.png`。

**关联**（CGGA 合并，Wilcoxon）：IDH 野生型中位风险 1.070 vs 突变型 −0.836（P<1e-16）；1p/19q 非共缺失 0.362 vs 共缺失 −0.738（P<1e-16）；MGMT 未甲基化 0.106 vs 甲基化 −0.263（P=0.0014）；分级 II/III/IV 中位 −0.868 / −0.280 / 1.252（Kruskal P=1.7e-52）。高低风险分组与三个标志物均强相关（Fisher P=1.6e-55 / 4.1e-19 / 0.016）。

**逐步校正多因素 Cox**（合并 complete-case，n=458，事件 272；风险分组 High vs Low 的 HR）：

| 模型 | HR (95% CI) | P | C-index |
|---|---|---|---|
| 仅风险分组 | 5.68 (4.28–7.52) | 1.4e-33 | 0.707 |
| + 年龄、分级 | 3.31 (2.38–4.60) | 9.9e-13 | 0.777 |
| + IDH | 2.75 (1.93–3.92) | 1.9e-8 | 0.782 |
| + 1p/19q | 2.62 (1.85–3.70) | 6.0e-8 | 0.800 |
| + MGMT（全模型） | 2.61 (1.84–3.69) | 6.4e-8 | 0.799 |

分队列全模型：CGGA_325 HR 3.64 (2.00–6.61)，P=2.3e-5；CGGA_693 HR 2.41 (1.54–3.78)，P=1.2e-4。

**分子亚组**（组内中位分组，合并）：IDH 野生型 HR 2.24 (1.70–2.95)，IDH 突变型 HR 1.63 (1.13–2.36)；1p/19q 非共缺失 HR 3.84 (3.00–4.91)，共缺失 HR 2.22 (0.95–5.17, P=0.066, 仅 23 事件)；MGMT 未甲基化 HR 4.53 (3.23–6.36)，甲基化 HR 4.22 (2.92–6.09)；交互 P = 0.598 / 0.216 / 0.577。

**口径**：风险评分与 IDH/1p19q/MGMT 明显共享信息，校正后仍独立但效应从 5.68 缩小到 2.61；TCGA 现有临床表没有 IDH/1p19q/MGMT 字段，本轮分子校正在 CGGA 完成。

## TCGA 分子亚型验证（11d，2026-12-14 实跑，cBioPortal PanCancer Atlas 2018）

- 数据：`data/raw/cbioportal/{lgg_tcga_pan_can_atlas_2018,gbm_tcga_pan_can_atlas_2018}_{patient,sample}_clinical.json`；整理为 `data/processed/TCGA_molecular_subtype.csv`（LGG：IDHmut-codel 167、IDHmut-non-codel 248、IDHwt 92；GBM：IDHwt 114、IDHmut-non-codel 7、未分类 5）。
- 脚本 `scripts/11d_tcga_molecular.R`；658 例完全匹配（风险按训练 mu/sds/beta 与 cut_off −0.475 计算，High 329 / Low 329）；617 例有 SUBTYPE，613 例 IDH/1p19q 可用（4 例未分类、41 例无亚型）。TCGA 无 MGMT 字段。
- 关联：IDH 野生型中位风险 1.935 vs 突变型 −1.039（P<1e-16）；1p/19q 非共缺失 −0.080 vs 共缺失 −1.094（P<1e-16）；分级 II/III/IV 中位 −1.209/−0.380/2.108（Kruskal P=1.6e-75）；低风险组 97.5% IDH 突变 vs 高风险组 35.4%（Fisher P=1.1e-69）；1p/19q 共缺失 40.4% vs 11.9%（P=5.5e-16）。
- 逐步校正 Cox（complete-case n=612，事件 206，High vs Low）：仅分组 HR 7.71 (5.53–10.76)，P=2.9e-33，C=0.756；+年龄、分级 3.01 (1.99–4.55)，P=1.7e-7，C=0.857；+IDH 2.16 (1.36–3.44)，P=1.1e-3，C=0.871；+1p19q 2.58 (1.69–3.94)，P=1.2e-5，C=0.871；+IDH+1p19q 2.06 (1.30–3.27)，P=2.1e-3，C=0.874。
- 亚组内（组内中位分组）：IDH 野生型 HR 2.04 (1.43–2.93)、突变型 2.52 (1.52–4.18)、1p19q 非共缺失 8.35 (5.85–11.93)、共缺失 4.43 (1.48–13.22)、LGG 4.19 (2.72–6.46)、GBM 1.79 (1.23–2.60)；交互 P=0.991（IDH）/0.231（1p19q）。
- 输出：`results/tables/tcga_molecular_association.csv`、`tcga_molecular_group_dist.csv`、`tcga_molecular_grade_medians.csv`、`tcga_molecular_cox.csv`、`tcga_molecular_subgroups.csv`；图 `Tcga_risk_by_marker.png`、`Tcga_molecular_forest.png`、`Tcga_subgroup_forest.png`；日志 `results/logs/tcga_molecular.log`。
- 口径：与 CGGA 一致——风险评分与 IDH/1p19q 高度相关，校正后仍独立但效应明显缩小（TCGA 7.71→2.06；CGGA 5.68→2.61），写「独立但部分重叠」；MGMT 只在 CGGA 可评估。

## 外部校准与决策曲线（12b，2026-12-14 实跑，CGGA）

脚本 `scripts/12b_external_calibration.R`；结果 `results/tables/external_calibration_summary.csv`、`external_DCA_36m.csv`；图 `Cal_ext_CGGA325.png`、`Cal_ext_CGGA693.png`、`DCA_ext.png`。

| 队列 | 时间点 | 预测事件率 | 观察事件率 | O/E | 校准斜率 |
|---|---|---|---|---|---|
| CGGA_325 | 12 月 | 0.113 | 0.190 | 1.68 | 0.73 |
| CGGA_325 | 36 月 | 0.383 | 0.442 | 1.15 | 0.73 |
| CGGA_325 | 60 月 | 0.531 | 0.550 | 1.04 | 0.73 |
| CGGA_693 | 12 月 | 0.106 | 0.161 | 1.52 | 0.59 |
| CGGA_693 | 36 月 | 0.356 | 0.410 | 1.15 | 0.59 |
| CGGA_693 | 60 月 | 0.511 | 0.496 | 0.97 | 0.59 |

36 月 IPCW 决策曲线：在约 0.05–0.6 阈值区间，风险评分模型净获益高于「全部治疗/全部不治疗」，两份队列一致。口径：外部校准使用训练集 H0 + 队列内 z-score 风险分；12 月低估早期死亡、斜率<1，论文只写「方向一致、校准随时间改善、需谨慎解释绝对风险」。

## M11 结果（2026-12-14 实跑：GSE243848 / GSE273549 / GSE274090）

**数据核查先发现一件事**：GSE273549 与 GSE243848 是同一个实验的两次提交（标题、"8 例 GSC、DMSO vs RSL3 3uM、常氧/低氧 24h"设计完全相同），GSE273549 是其中 5 例 GSC 的子集——同名样本的对数表达相关 r≈0.997，三个对比的逐基因 delta 相关 0.85–0.94。**只能当技术一致性检查，不能算独立验证**，论文里别数成两个独立数据集。

**扰动确实起效**（GSE243848，8 例 GSC 配对，RSL3@常氧 vs 对照）：

| 标志基因 | log2FC | P_adj |
|---|---|---|
| SLC7A11 | +2.03 | 0.0038 |
| FTH1 | +1.30 | 5.4e-4 |
| HMOX1 | +1.61 | 0.015 |
| GPX4 | −0.37 | 0.017 |
| NFE2L2 | −0.10 | 0.017 |
| ACSL4 / LPCAT3 | −0.21 / −0.21 | 0.08 / 0.10 |
| CHAC1 | +0.29 | 0.68（**这个经典标志在本数据里没动**，别拿它当依据） |

FerrDb 基因集整体只有轻微移动：平均 delta 0.048 vs 非 FerrDb 0.030，Wilcoxon P=0.055；BH 显著上调 49 个、下调 58 个。

**核心基因的响应是"异质"的**（log2FC；* = P<0.05）：

| 基因 | RSL3 常氧 | RSL3 低氧 | 低氧 vs 对照 | 放疗抵抗 vs 对照 | shIFI16 vs shNC | 一致性得分 |
|---|---|---|---|---|---|---|
| KIF20A | −0.91* | −0.77* | −0.11 | −0.04 | −0.21 | **−2** |
| TIMP1 | −0.08 | +0.04 | +0.22* | −0.29 | −0.73* | 0 |
| CAPG | +0.95* | +0.34 | +0.44 | −1.41* | −1.17* | −1 |
| HOTAIR | +0.98（P=0.079） | −0.49 | +0.83 | −0.18 | +0.06 | 0 |
| STEAP3 | +0.04 | +0.24* | −0.30* | +1.03* | −0.40* | 0 |
| GALNT14 | +0.22 | +0.35* | −0.50* | 0.00 | 0.00 | 0 |
| GLS2 | +0.28 | −0.34 | +0.03 | −0.33* | +0.03 | +1 |

（一致性得分 = 每项对比里，若 P<0.05 且方向与该基因在 bulk 肿瘤的方向一致记 +1、相反记 −1、不显著记 0，五项相加。）

**GSE274090（U251MG 放疗抵抗模型，3 vs 3）**：放疗抵抗组 HMOX1 +3.02、IFI16 +2.06、STEAP3 +1.03（均 P_adj<0.05），CAPG −1.41、GLS2 −0.33；shIFI16 后 IFI16 −3.97、HMOX1 −0.53、STEAP3 −0.40、TIMP1 −0.73、CAPG −1.17。HMOX1/IFI16 轴与原文一致（属模型内的正向对照）。

**诚实结论**：
1. 扰动有效，模型不是空转；
2. 7 个核心基因**不是统一的"铁死亡响应模块"**：KIF20A 在 RSL3 下反而显著下调（它在 bulk 肿瘤里是上调的，提示它是增殖标志、被铁死亡应激抑制，不是铁死亡驱动因子）；CAPG 在 RSL3 常氧上调；STEAP3 响应方向随情境翻转（放疗抵抗升 / shIFI16 降）；HOTAIR、TIMP1、GALNT14 大多不显著；
3. 论文表述应为"**部分核心基因随铁死亡/放疗应激显著变化**，机制具情境依赖性"，不能写"全部核心基因被铁死亡诱导/抑制"。

图：`Perturb_markers.png`（扰动起效证据）、`Perturb_RSL3_core.png`（逐株配对）、`Perturb_core_heatmap.png`（一致性热图）、`Perturb_IFI16_axis.png`；表：`perturb_core_consistency.csv`、`perturb_RSL3_contrasts.csv`、`perturb_radioresistant.csv`、`perturb_shIFI16.csv`。

## 免疫交叉验证（MCP-counter + xCell，2026-12-14 实跑）

为了确认前面 ssGSEA 13 群的结果不是基因集选择造成的，用两个独立算法做交叉验证（脚本 `scripts/19_immune_validation.R`；Rlibs 中新增 MCPcounter 1.2.0 与 xCell 1.1.0，签名基因表在 `data/metadata/mcpcounter_genes.txt`）：

- **MCP-counter（TCGA 658 + CGGA_693 404）**：TCGA 校正年龄、分级、性别后，10/10 群在高风险组均更高：Fibroblasts β=1.109（BH P=5.5e-30）、T cells 0.784（6.8e-24）、Monocytic lineage 0.547（1.9e-8）、CD8 T cells 0.488（3.2e-5）、B lineage 0.381（5.8e-9）、Myeloid dendritic cells 0.381（4.0e-7）、Cytotoxic lymphocytes 0.334（1.7e-5）、Neutrophils 0.311（4.0e-7）、Endothelial cells 0.190（2.4e-4）、NK cells 0.183（3.0e-6）。**CGGA_693 同向 10/10**（Fibroblasts rho=0.719，T cells 0.453 等）。
- **xCell（TCGA 658）**：ImmuneScore（β=0.022, BH P=1.1e-4）、StromaScore（0.012, 0.0042）、MicroenvironmentScore（0.034, 1.1e-5）、巨噬细胞 M1/M2、单核、aDC/cDC、CD4+ Tem、B-cells 升高；但 **CD8+ T-cells（−0.0009, P=0.025）、CD4+ Tcm（−0.0166, 1.0e-11）、Tregs（−0.0081, 2.9e-4）、浆细胞** 偏低。
- **与 ssGSEA 一致性**：9 个可映射群中 6 个方向一致（CD4 T、CD8 T、NK、单核、中性粒、成纤维），**B 细胞、树突状细胞、内皮细胞 3 个方向相反**（ssGSEA 偏低，MCP-counter 偏高）。
- **因此免疫结论改为**：稳健的是「高风险组的髓系/间质成分（成纤维细胞、单核/巨噬、综合免疫与间质评分）更高」；T 细胞方向算法依赖；论文不能只报一个算法，也不能写「高风险组免疫抑制」。

表：`immune_mcpcounter_tcga.csv`、`immune_mcpcounter_cgga693.csv`、`immune_mcpcounter_diff.csv`、`immune_xcell_tcga.csv`、`immune_xcell_diff.csv`、`immune_method_concordance.csv`；图：`Immune_mcpcounter_boxes.png`、`Immune_xcell_boxes.png`；日志：`results/logs/immune_validation.log`。

## 增量价值 benchmark（2026-12-14 实跑）

脚本 `scripts/20_benchmark.R`；嵌套 Cox 的 C-index + LRT，以及 FerrDb 可检出基因的平均 z 分作为通用铁死亡活性对照：

| 队列 | 基线模型 | 基线 C | +风险分 C | ΔC | LRT P |
|---|---|---|---|---|---|
| TCGA | 年龄+性别+分级 | 0.841 | 0.871 | +0.030 | 1.8e-21 |
| TCGA | +IDH+1p19q | 0.867 | 0.880 | +0.013 | 2.7e-11 |
| CGGA 合并 | 年龄+分级+队列 | 0.754 | 0.773 | +0.019 | 8.8e-11 |
| CGGA 合并 | +IDH+1p19q+MGMT | 0.790 | 0.797 | +0.007 | 2.6e-6 |

- 风险分与 FerrDb 平均 z 分相关 rho 0.619（TCGA, P<2e-16）/0.455（CGGA_693, P<2e-16），但单变量 C-index 明显更高：0.857 vs 0.723（TCGA）、0.717 vs 0.590（CGGA_693）。
- 口径：增量统计显著但数值不大（ΔC 0.007–0.030），不能写「取代临床/分子分型」；FerrDb 平均 z 分是自建对照，不是已发表签名。
- 文件：`results/tables/benchmark_incremental.csv`、`benchmark_ferrdb_score.csv`；图 `Benchmark_cindex.png`；日志 `results/logs/benchmark.log`。

### 与方案的两处偏差（已决策，需在论文方法里说明）

1. **GSE13041 只取 GPL96 子平台（191 例）**，而不是三个平台合计 267 例。原因：GPL96/570/8300 三个平台混合会引入批次效应；GPL96 是主队列且样本最多。已把 `scripts/01_download_geo.R` 改为“自动取样本数最多的子平台”。
2. **GSE16011 在 GEO 里没有生存字段**，但原始论文 Gravendeel et al. 2009 的补充表中有 OS/生存状态。处理：从补充表 PDF 解析样本级生存（271 例有生存时间、238 事件进入外部验证；4 例无生存时间与 1 例 0 月随访 406 主分析排除；0 月按 0.12 月保留的敏感性分析 272/239，C-index 0.707），GSE16011 作为第 5 个外部验证队列（5 基因评分）；该处理已在 Methods 和 Limitation 中注明来源。
3. **GSE147352 用 limma（trended empirical Bayes）在 DESeq2-normalized counts 的 log2(x+1) 上做差异分析**，而非直接运行 DESeq2；原因是用户要求复现/统一流程且 GSE147352 提供的是归一化计数。方法里如实写明（脚本 `05_deg_rnaseq.R`）。


## 药物靶点富集与候选药作用方向（22/22b，2026-12-15 实跑）

**数据/方法**：① DGIdb GraphQL 查询 7 核心基因、41 候选基因和 oncoPredict top 12 敏感 + top 12 耐药药的直接互作；② Enrichr（DGIdb_Drug_Targets_2024、DSigDB）对 TCGA 高风险 vs 低风险 limma DEG（FDR<0.05 且 |logFC|>0.5：上调 3837、下调 2806）、41 候选基因、7 核心基因做药物靶点富集；③ 将候选药靶点映射回 TCGA 表达，计算靶点 median log2FC（High vs Low）及背景校正 Fisher（靶点 vs 非靶点基因，BH）。

**主要结果**

| 分析 | 结果 |
|---|---|
| 7 核心基因 → DGIdb 直接互作 | 只有 GALNT14→MITOXANTRONE (0.836)/CISPLATIN (0.205)/FLUOROURACIL (0.254)/DOXORUBICIN (0.138)；CAPG→VINCRISTINE (0.755)；其余 5 个核心基因无记录。Enrichr core_7 仅这 5 条（BH q≈0.046），每药仅 1 基因，提示级 |
| 高风险上调基因 → DGIdb/DSigDB | DGIdb 576 条目中 11 条 q<0.05；top COLLAGENASE CLOSTRIDIUM HISTOLYTICUM (p=5.4e-8)；DSigDB 1371 条显著（Tetradioxin、calcitriol、Dasatinib CTD 等） |
| 高风险下调基因 → DGIdb/DSigDB | DGIdb top PRIMIDONE (p=6.8e-10)、PREGABALIN、TOPIRAMATE、GABAPENTIN、ISOFLURANE（GABA/电压门控通道，反映神经元基因丢失） |
| 41 候选基因 → DGIdb | 15 条显著：TEMOZOLOMIDE（CDKN2A/IDH1/TP53，p=5.3e-6）、CISPLATIN（RGS4/GALNT14/IDH1/TP53/CD44，p=7.7e-6）等；靶点主要来自 TP53/IDH1/VEGFA 等常见肿瘤基因 |
| 候选药靶点表达方向 | GEMCITABINE 97 个靶点中 71 个（73.2%）高风险上调（Fisher p=8.7e-5，BH q=0.0013，median log2FC=0.297）；DAPORINAD 7/10；LAPATINIB 18/32；VORINOSTAT 27/49；DASATINIB 41/79；NAVITOCLAX/LINSITINIB/ENTOSPLETINIB 靶点中位 logFC 为负；除 GEMCITABINE 外 BH 后均不显著 |

- **口径**：药物靶点富集仅作假设生成；41 候选基因富集命中不来自 7 个核心基因；DSigDB 是扰动表达谱而非直接靶点；不能写「药物通过该靶点起效」或临床用药结论。DGIdb 返回别名已按前缀映射（`dgidb_drug_alias_map.csv`），合并同一母药后 16 种药。
- 文件：`results/tables/TCGA_risk_DEG.csv`、`dgidb_core_interactions.csv`、`dgidb_candidate_interactions.csv`、`dgidb_predicted_drug_targets.csv`、`dgidb_drug_alias_map.csv`、`enrichr_drugtargets.csv`、`enrichr_drugtargets_top.csv`、`drug_target_risk_alignment_targets_merged.csv`、`drug_target_risk_alignment_merged.csv`；图 `Drug_target_enrichment_risk_up.png`、`Drug_target_enrichment_candidates.png`、`Drug_target_risk_alignment.png`；日志 `results/logs/drug_target.log`、`results/logs/drug_target_relabel.log`。

## 细胞通讯（CellChat，GSE84465，2026-12-15 实跑）

**方法**：CellChat v2.2.0.9001 + 人 CellChatDB；GSE84465 的 3542 个细胞、6 个细胞群；`nboot = 100`、seed = 2026；P<0.05 的显著配体-受体对；`netAnalysis_computeCentrality` 计算中心性（scripts/23 与 23b）。

- **总体**：1711 个显著配体-受体对、93 条通路、总互作强度 12.85；总互作数 1711（每对=1）
- **Top 10 通路（总通信概率）**：PTN 1.541、PSAP 1.446、CypA 1.125、GABA-A 0.978、NCAM 0.885、COLLAGEN 0.835、LAMININ 0.638、GABA-B 0.621、NRXN 0.560、MHC-II 0.417；其后 CNTN、SPP1、Glutamate、FN1、ApoE、APP、GAP、MK、THBS、COMPLEMENT
- **信号角色**：发出（outgoing）最强 Neuron 3.28、Pericyte 3.04、Astrocyte 2.01、Oligodendrocyte 1.57、Myeloid 1.62、Malignant 1.34；接收（incoming）最强 Astrocyte 4.14、Neuron 2.78、Pericyte 1.65、Malignant 1.62、Myeloid 1.34、Oligodendrocyte 1.32
- **核心基因相关 LR**：仅 GLS2（谷氨酸能配体复合物，54 条 LR；最高 Glu-SLC1A1_GLS2→GRM3 0.0037）；TIMP1、CAPG、KIF20A、HOTAIR、STEAP3、GALNT14 均无显著 LR

**口径**：单数据集、横断面关联；Neuron 16 个、Pericyte 47 个细胞过少会放大 outgoing 强度；未做高低风险组间通信差异；高低铁死亡组间差异见下一节（仅探索性）。细胞通讯只作为探索性背景，不能写核心基因通过某信号轴调控微环境。

**输出**：`results/tables/cellchat_summary.csv`、`cellchat_LR_pairs.csv`、`cellchat_core_gene_pairs.csv`、`cellchat_core_gene_agg.csv`、`cellchat_net_count.csv`、`cellchat_net_weight.csv`、`cellchat_pathway_infoflow.csv`；`results/model/cellchat_GSE84465.rds`；图 `cellchat_net_weight.png`、`cellchat_net_count.png`、`cellchat_net_heatmap.png`、`cellchat_pathway_infoflow.png`、`cellchat_top3_bubble.png`、`cellchat_signaling_role_scatter.png`、`cellchat_signaling_role_outgoing.png`、`cellchat_signaling_role_incoming.png`；日志 `results/logs/cellchat.log`。

## 高低铁死亡组间细胞通讯差异（2026-12-15 实跑，GSE84465）

**分组设计**：按全体细胞 Ferroptosis1 中位数 0.08378 分 HighFerr/LowFerr。直接分组会混入细胞组成差异（高分组髓系占 75%），因此按细胞类型分层等量无放回抽样：剔除 Neuron（16 个），保留 Myeloid/Malignant/Oligodendrocyte/Astrocyte/Pericyte，每类取两组最小数 757/605/20/28/15 → 每组 1425 个细胞（seed 2026）。CellChat 参数 nboot=50、CellChatDB.human，重跑两组（scripts/24_cellchat_ferro_group.R、24b_cellchat_ferro_posthoc.R）。

| 组 | 细胞数 | 显著 LR（细胞对层面） | 通路数 | 总互作强度 |
|---|---|---|---|---|
| HighFerr | 1425 | 1481 | 89 | 16.96 |
| LowFerr | 1425 | 849 | 72 | 6.27 |

- **HighFerr 更高的通路（prob_high − prob_low）**：PTN +1.526（2.94×）、LAMININ +1.347（5.72×）、COLLAGEN +1.283（2.55×）、PSAP +1.077（2.12×）、SPP1 +0.718（4.52×）、MHC-II +0.632、MK +0.501、CypA +0.417、THBS +0.367、FN1 +0.326
- **LowFerr 相对更高**：NCAM、NOTCH、THY1、AGRN、CD39、CD46 等（神经黏附/发育与补体调节）
- **Top LR 差异（High − Low）**：Myeloid→Malignant SPP1–CD44 +0.203；Oligodendrocyte→Malignant SPP1–CD44 +0.182；Oligodendrocyte→Oligodendrocyte MAG–MAG +0.169；Pericyte→Malignant FN1–CD44 +0.132、COL1A2–CD44 +0.131；Pericyte/Oligodendrocyte→Astrocyte PSAP–GPR37L1 +0.125/+0.116；PSAP–GPR37 多对
- **全局差异**：25 个细胞对方向差异全为正，体现的是高分组整体通讯更活跃，而非单条通路特异变化

**解读边界（重要）**：分组是按细胞铁死亡评分而不是按患者，同一患者细胞会同时进入高低组，属伪重复；分层等量抽样把检验力降低到 1425 细胞/组、nboot=50；这是单一数据集的横断面推断，只能写「高铁死亡活性细胞整体通讯更活跃，SPP1/FN1–CD44 与 PSAP–GPR37L1 轴值得关注」，不能写成高/低铁死亡亚型患者的通讯差异。

**输出**：`results/tables/cellchat_ferro_group_summary.csv`、`cellchat_ferro_group_pathway.csv`、`cellchat_ferro_group_LRdiff.csv`；`results/model/cellchat_ferro_high.rds`、`cellchat_ferro_low.rds`；图 `cellchat_ferro_pathway_diff.png`、`cellchat_ferro_diff_network.png`、`cellchat_ferro_diff_heatmap.png`、`cellchat_ferro_net_heatmap.png`、`cellchat_ferro_rankNet.png`；日志 `results/logs/cellchat_ferro_group.log`、`cellchat_ferro_group_posthoc.log`。

## 图表部署（主图 vs 补充，详见报告附录 C）

当前版本（2026-12-15，投稿版）按 **9 个 Results 重组为 9 张矢量主图**：`results/figures_main_vector/Fig1_Discovery_and_DEG.pdf` ～ `Fig8_Drug_Perturbation.pdf`，合并版 `Main_Figures_1-9_vector.pdf`；每张面板的独立矢量 PDF 在 `results/figures_vector/`（全部面板 PDF + labels），可直接在 Adobe Illustrator 中逐面板修改；PNG 预览在 `results/figures_main/`（9 张新预览 + 早期 11 张旧预览保留追溯）。拼版脚本 `scripts/27_compose_vector_figures.py`，矢量面板包装器 `scripts/26_vector_wrapper.R`，补充面板 `scripts/26_extra_vector_panels.R`。补充图编号已按 Results 逻辑重组为 10 张组图（Fig. S1–S10：S7 单细胞、S8 CellChat、S9 药靶与扰动、S10 DepMap/CPTAC 细节）。资源统计：results/tables 136 个 CSV、results/figures 114 张 PNG。新增 `scripts/47_scRNA_noncore_sensitivity.R`：在 GSE84465 中排除 7 个核心基因后用 471 个 FerrDb 基因重算 FerroptosisNoncore 评分，恶性细胞 core score 与去核心评分的 Spearman rho=0.445（P=6.17e-74；含核心基因为 0.486），结果见 `results/tables/scRNA_ferroptosis_noncore_sensitivity.csv` 与 Table S7。**2026-12-15 排版修订（第二轮）**：不再强制 12 栏拉伸面板；每张图固定宽 960 pt，按面板自然尺寸统一缩放（同一张图内所有面板共用同一缩放系数，字号一致），行内居中、高度自适应。主图高度 760–1583 pt（宽高比 0.79–1.65），补充图高度 559–1367 pt（宽高比 0.58–1.42）；原 S7（11 面板）拆为 S7（单细胞 6 面板）/S8（CellChat 5 面板）并顺延为 S9。新增 `scripts/40_replot_panels.R`：WGCNA 模块按「颜色 + GO-BP 功能」写作 Blue (ECM/angiogenic) / Brown (cell-cycle/mitosis) / Turquoise (neuronal/synaptic) / Grey (unassigned)，并新增 `scripts/41_wgcna_relabel.R` 与 `results/tables/WGCNA_module_annotation.csv`、`WGCNA_module_GO_BP.csv` 记录命名依据；所有星号箱线图/小提琴图按「* P<0.05, ** P<0.01, *** P<0.001, ns」统一标注（检验与校正方法见 Methods/图注）。图号与面板顺序以《论文Methods与Results草稿》图注与《论文Introduction与Discussion草稿》3.4 节为准。

**8 张主图与 Results 对应**：Fig1 发现队列与差异表达（流程/PCA/火山/top50/一致性/GO/KEGG）；Fig2 WGCNA；Fig3 候选与机器学习；Fig4 预后模型与 PH 敏感性；Fig5 外部验证/临床/分子独立性；Fig6 免疫微环境（ssGSEA/MCP-counter/xCell）；Fig7 单细胞定位与细胞通讯（GSE84465+Neftel+CellChat）；Fig8 药敏与扰动验证（oncoPredict+RSL3/放疗抵抗/IFI16 轴）。

弃用 2 张重复图：`GSE147352_volcano.png`（与 DEG_volcano_GSE147352.png 重复）、`DEG_logFC_GSE50161.png`（并入 S2 可选）。

## 补充图与补充表格（2026-12-15 重组，矢量 PDF + Excel 整合）

按正文 Results 1–8 的逻辑，补充图由原始单图重组为 **10 张组图（Fig. S1–S10）**，全部为矢量 PDF：

- 单张组图：`results/figures_supp_vector/Figure_S1_*.pdf` ～ `Figure_S9_*.pdf`（每张一个标题 + A/B/C…面板）
- 合并版：`results/figures_supp_vector/Supplementary_Figures_S1-S10_vector.pdf`（9 页）
- 独立面板：`results/figures_vector/`（矢量 PDF）；PNG 预览在 `results/figures/`
- 拼版脚本：`scripts/29_assemble_supp_figures.py`；新增诊断面板脚本 `scripts/28_supp_panels.R`；标题条 `scripts/30_supp_vector_titles.R`
- 组图与面板对应：S1 质控与跨平台复制（A–D 共 4 面板）、S2 WGCNA 诊断（A–C，3）、S3 筛选诊断（A–C，3）、S4 模型诊断/增量价值/通路（A–G，7）、S5 扩展验证与分子亚型（A–I，9）、S6 免疫交叉验证（A–C，3）、S7 单细胞（A–F，6）、S8 细胞通讯 CellChat（A–E，5）、S9 药靶与扰动（A–D，4）

补充表格整合为一份 Excel：

- 文件：`Supplementary_Tables_S1-S27.xlsx`（约 30 MB）
- 结构：`Contents` sheet（使用说明 + Table S1–S27 映射表）+ 27 个 Table sheet（`S1_…` ～ `S27_…`）
- 正文主表：`论文Methods与Results草稿.docx` 第五节现给出 3 张已排序引用的三线主表（Table 1 六基因模型系数、Table 2 外部验证、Table 3 临床/分子校正独立性）；全文已引用 Table 1–3。
- 补充表 S1 现含三块：A. 数据来源与样本构成（Data sources）、B. 主图/补充图溯源（Figure provenance）、C. GSE4290 探针注释；其余 S2–S21 不变；S22–S24 为三项审计结果（已发表签名 benchmark、WGCNA 循环性敏感性、nested CV）
- 每个 sheet 内按来源 CSV 分段（灰色 `▍Source: 文件名 (n rows × k cols)` + 表头），整合了 `results/tables/` 下全部 **136 个 CSV**；未改动数字
- 生成脚本：`scripts/32_build_excel.py`
- Table S1–S27 标题与对应文件见 `Contents` sheet 的映射表


## 审计补强（2026-12-15，回应设计缺陷与循环性/过拟合追问）

三项审计均已完成（脚本 exit 0），结果写入 Supplementary Tables S22–S24、Methods 2.16/3.16、第二版报告 7.4、Introduction/Discussion 2–3 段与 6 段：

1. **已发表铁死亡签名对比**（`scripts/34_audit_signature_benchmark.R`）
   - 重建 Chen 2021（11 基因）、Zheng 2021（12 基因）、Yun 2022（7 基因）已发表系数，与本研究模型同队列、同指标比较。
   - C-index（TCGA / CGGA325 / CGGA693）：本研究 0.857 / 0.753 / 0.717；Chen 0.839 / 0.773 / 0.662；Zheng 0.800 / 0.737 / 0.674；Yun 0.773 / 0.678 / 0.645。TCGA 与 CGGA693 本研究最高，CGGA325 略低于 Chen；不得宣称优于所有签名。
   - 表：`results/tables/audit_signature_benchmark.csv`。
2. **WGCNA 循环性敏感性**（`scripts/35_audit_wgcna_circularity.R`）
   - FerrDb 473 基因评分（GSE4290）分别去掉 7 核心基因/41 候选基因后，与原评分 r=0.995 / 0.962；蓝色（ECM/血管生成）模块-铁死亡相关 0.787→0.735/0.675，棕色（细胞周期/有丝分裂）模块 0.352→0.304/0.200，绿松石（神经元/突触）模块 −0.477→−0.446/−0.441；三交集仍为 7 基因；hub 221→214/216。说明模块关联不是核心基因自评分的循环产物，但去掉候选后效应仍有减弱。
   - 表：`audit_wgcna_module_trait.csv`、`audit_wgcna_hub_overlap.csv`、`audit_wgcna_candidate_gs.csv`。
3. **Nested CV**（`scripts/36_audit_nested_cv.R`）
   - 5 折外循环 ×10 次重复，每折训练集做 单因素 Cox(P<0.05) + 10 折 LASSO-CV + Cox；TCGA 40/41 候选（PIEZO1 在 TCGA_expr 中缺失）。
   - 外折平均 C-index 0.848（中位 0.851，范围 0.793–0.897），对比表观 0.857，乐观度约 0.009；选择频率：KIF20A/TIMP1/CAPG/GALNT14/HOTAIR 与 ACADSB 100%，GLS2 98%，CP 82%，SOX2 78%，DDIT4 76%，STEAP3 72%。
   - 表：`audit_nested_cv_summary.csv`、`audit_nested_cv_folds.csv`、`audit_nested_cv_selection_freq.csv`；图 `results/figures/Audit_nested_cv.png`。

**收敛后的口径**：模型定位仍为「泛胶质瘤（以 LGG 为主）的铁死亡相关预后分层工具」，不改写为机制驱动/GBM 专用；GSE273549 非独立、TIMP1/STEAP3 跨队列来源差异、CellChat 细胞水平伪重复、药靶稀疏等阴性/局限保持原样写入。

## 2026-12-15 补充：方法/结果中的审计章节与主表
- Methods 草稿：Methods 2.16–2.17 + Results 3.16/3.9 已写入审计与正交验证；Table 1–3 为三线主表并已正文引用；SUPP 图注 S1–S10 与补充表 S1–S27 已更新。
- Introduction/Discussion 草稿：Discussion 2–3 段与 6 段补入审计与选择稳定性说明；当前 14 页。
- 第二版完整报告：7.4 节记录审计；附录 A/B/C 为早期版本记录（历史文件），当前投稿数字以主稿、Methods 草稿、README 与 numbers_manifest.csv 为准。

## 三项审计补强结果（2026-12-15）

1. **已发表签名对比（Table S22）**：与 Chen 2021（11 基因）、Zheng 2021（12 基因）、Yun 2022（7 基因）在 TCGA/CGGA 中同指标比较。C-index：TCGA 本研究 0.857 > Chen 0.839 > Zheng 0.800 > Yun 0.773；CGGA693 本研究 0.717 > Zheng 0.674 > Chen 0.662 > Yun 0.645；CGGA325 本研究 0.753，略低于 Chen 0.773，高于 Zheng 0.737 与 Yun 0.678。
2. **WGCNA 循环性敏感性（Table S23）**：从 FerrDb 铁死亡评分中剔除 7 个核心基因或 41 个候选基因后：评分与原评分相关 r=0.995 / 0.962；蓝色（ECM/血管生成）模块与铁死亡相关仍最高（0.735 / 0.675 vs 原 0.787）；三交集仍为同一 7 个基因；21 个在 5000 基因网络中的候选基因 GS 相关 r=0.999（平均 |ΔGS|=0.031）。
3. **Nested CV（Table S24）**：5 折外层 × 10 重复（40 个可评估候选，PIEZO1 缺失于 TCGA）平均 C-index 0.848（中位 0.851，范围 0.793–0.897），与表观 0.857 接近（optimism ≈0.009）；KIF20A/TIMP1/CAPG/GALNT14/HOTAIR/ACADSB 100% 入选，GLS2 98%，STEAP3 72%。

脚本：`scripts/34_audit_signature_benchmark.R`、`scripts/35_audit_wgcna_circularity.R`、`scripts/36_audit_nested_cv.R`。
