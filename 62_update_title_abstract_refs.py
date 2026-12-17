from docx import Document
from copy import deepcopy
import re

PATH = "论文完整投稿稿.docx"
doc = Document(PATH)
paras = doc.paragraphs

# 1) Title: remove over-claiming 'proteogenomic'
title = paras[0]
assert "proteogenomic" in title.text
title.runs[0].text = title.runs[0].text.replace("proteogenomic", "proteomic")

# 2) Structured abstract, 255 words
abstract = [
    ("Background: ", "Glioma remains largely incurable, and ferroptosis-related prognostic signatures are often derived from single cohorts without orthogonal validation; their cell-of-origin and functional relevance remain unclear."),
    ("Methods: ", "We integrated TCGA-LGG/GBM (n = 658), two CGGA cohorts, six GEO cohorts (GSE4290, GSE147352, GSE50161, GSE13041, GSE83300 and GSE16011), FerrDb v2, two single-cell datasets, perturbation datasets and DepMap/CPTAC resources. Differential expression, WGCNA, three-way intersection and machine-learning stability selection were used to construct a Cox model, followed by external validation, calibration and decision-curve analysis, clinical and molecular-subtype adjustment, immune and single-cell analyses, and proteomic, dependency and perturbation validation."),
    ("Results: ", "From 1,626 high-confidence differentially expressed genes, 221 WGCNA hub genes and 564 FerrDb genes, 41 candidates yielded seven core genes; backward selection produced a six-gene score (KIF20A, CAPG, TIMP1, GLS2, HOTAIR and GALNT14). In the TCGA training cohort the score predicted overall survival (C-index 0.857; bootstrap-corrected 0.854), and it validated in five external cohorts (C-index 0.548–0.709; two CGGA cohorts 0.753 and 0.717). It remained independently associated with survival and modestly improved discrimination beyond clinical and molecular variables (ΔC-index 0.007–0.030), but performed poorly within GBM. Single-cell and perturbation analyses showed heterogeneous cell-of-origin and responses, with KIF20A downregulated by RSL3. Orthogonal validation supported KIF20A dependency in 62.5% of glioma lines, CPTAC mRNA–protein concordance and the six-gene mRNA score (HR 1.37, P = 0.014), whereas the four-protein surrogate failed; erastin altered KIF20A, STEAP3, CAPG and GLS2 in U87 cells."),
    ("Conclusions: ", "The score is a pan-glioma, predominantly LGG-oriented prognostic stratification tool with modest added value, not a GBM-specific or mechanistic biomarker; functional validation is needed."),
]
for p, (label, body) in zip(paras[9:13], abstract):
    assert len(p.runs) >= 2 and p.runs[0].bold is True
    p.runs[0].text = label
    p.runs[1].text = body
    for r in p.runs[2:]:
        r._element.getparent().remove(r._element)
wc = sum(len((a+b).split()) for a,b in abstract)
assert 250 <= wc <= 300, wc

# 3) Insert citations for new references into Methods/Intro text (all target paragraphs currently single-run)
def rep(i, old, new):
    p = paras[i]
    assert p.text.count(old) == 1, (i, old, p.text.count(old))
    if len(p.runs) == 1:
        p.runs[0].text = p.runs[0].text.replace(old, new, 1)
    else:
        # fallback: join into first run, keeping its formatting
        txt = p.text.replace(old, new, 1)
        for r in p.runs[1:]:
            r._element.getparent().remove(r._element)
        p.runs[0].text = txt

rep(17, "[8-11]", "[8-11,20-22]")
rep(26, "limma was used", "limma [13] was used")
rep(26, "evaluated with limma.", "evaluated with limma [13].")
rep(26, "clusterProfiler against", "clusterProfiler [24] against")
rep(41, "MCP-counter (10 immune/stromal populations)", "MCP-counter [28] (10 immune/stromal populations)")
rep(41, "xCell (64 immune and stromal cell types", "xCell [29] (64 immune and stromal cell types")
rep(44, "analysed with Seurat.", "analysed with Seurat [33].")
rep(46, "from inferCNV)", "from inferCNV [34])")
rep(47, "with CellChat (v2.2.0.9001)", "with CellChat [32] (v2.2.0.9001)")
rep(52, "with oncoPredict (v1.3.1) using the GDSC2 training dataset", "with oncoPredict [30] (v1.3.1) using the GDSC2 [31] training dataset")
rep(56, "(GSVA 3.0.5) using the 50 MSigDB Hallmark gene sets", "(GSVA 3.0.5) [25] using the 50 MSigDB Hallmark gene sets [26,27]")
rep(64, "from the DepMap 24Q4 release (Chronos gene-effect scores).", "from the DepMap 24Q4 release [36] (Chronos gene-effect scores) [37].")
rep(64, "CPTAC GBM proteomic, mRNA and clinical data were obtained", "CPTAC GBM proteomic, mRNA and clinical data [35] were obtained")
rep(64, "was analysed with DESeq2", "was analysed with DESeq2 [23]")
rep(68, "GSE16011 (271 gliomas)", "GSE16011 (271 gliomas) [38]")

# 4) Append references [20]-[38], formatted like [19]
refs = [
"Stockwell BR, Friedmann Angeli JP, Bayir H, et al. Ferroptosis: a regulated cell death nexus linking metabolism, redox biology, and disease. Cell. 2017;171(2):273-285. doi:10.1016/j.cell.2017.09.021.",
"Jiang X, Stockwell BR, Conrad M. Ferroptosis: mechanisms, biology and role in disease. Nat Rev Mol Cell Biol. 2021;22(4):266-282. doi:10.1038/s41580-020-00324-8.",
"Chen X, Kang R, Kroemer G, Tang D. Broadening horizons: the role of ferroptosis in cancer. Nat Rev Clin Oncol. 2021;18(5):280-296. doi:10.1038/s41571-020-00462-0.",
"Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15(12):550. doi:10.1186/s13059-014-0550-8.",
"Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS. 2012;16(5):284-287. doi:10.1089/omi.2011.0118.",
"Hänzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics. 2013;14:7. doi:10.1186/1471-2105-14-7.",
"Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci U S A. 2005;102(43):15545-15550. doi:10.1073/pnas.0506580102.",
"Liberzon A, Birger C, Thorvaldsdóttir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Syst. 2015;1(6):417-425. doi:10.1016/j.cels.2015.12.004.",
"Becht E, Giraldo NA, Lacroix L, et al. Estimating the population abundance of tissue-infiltrating immune and stromal cell populations using gene expression. Genome Biol. 2016;17(1):218. doi:10.1186/s13059-016-1070-5.",
"Aran D, Hu Z, Butte AJ. xCell: digitally portraying the tissue cellular heterogeneity landscape. Genome Biol. 2017;18(1):220. doi:10.1186/s13059-017-1349-1.",
"Maeser D, Gruener RF, Huang RS. oncoPredict: an R package for predicting in vivo or cancer patient drug response and biomarkers from cell line screening data. Brief Bioinform. 2021;22(6):bbab260. doi:10.1093/bib/bbab260.",
"Iorio F, Knijnenburg TA, Vis DJ, et al. A landscape of pharmacogenomic interactions in cancer. Cell. 2016;166(3):740-754. doi:10.1016/j.cell.2016.06.017.",
"Jin S, Guerrero-Juarez CF, Zhang L, et al. Inference and analysis of cell-cell communication using CellChat. Nat Commun. 2021;12(1):1088. doi:10.1038/s41467-021-21246-9.",
"Hao Y, Hao S, Andersen-Nissen E, et al. Integrated analysis of multimodal single-cell data. Cell. 2021;184(13):3573-3587.e29. doi:10.1016/j.cell.2021.04.048.",
"Tirosh I, Izar B, Prakadan SM, et al. Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq. Science. 2016;352(6282):189-196. doi:10.1126/science.aad0501.",
"Wang LB, Karpova A, Gritsenko MA, et al. Proteogenomic and metabolomic characterization of human glioblastoma. Cancer Cell. 2021;39(4):509-528.e20. doi:10.1016/j.ccell.2021.01.006.",
"Tsherniak A, Vazquez F, Montgomery PG, et al. Defining a cancer dependency map. Cell. 2017;170(3):564-576.e16. doi:10.1016/j.cell.2017.06.010.",
"Meyers RM, Bryan JG, McFarland JM, et al. Computational correction of copy number effect improves specificity of CRISPR-Cas9 essentiality screens in cancer cells. Nat Genet. 2017;49(12):1779-1784. doi:10.1038/ng.3984.",
"Gravendeel LA, Kouwenhoven MC, Gevaert O, et al. Intrinsic gene expression profiles of gliomas are a better predictor of survival than histology. Cancer Res. 2009;69(23):9065-9072. doi:10.1158/0008-5472.CAN-09-2307.",
]
# locate last ref and next break paragraph
last_ref = paras[154]
assert last_ref.text.startswith("[19] ")
insert_point = paras[155]._p  # empty paragraph before 'Figure legends'
template = last_ref
for k, text in enumerate(refs, start=20):
    newp = deepcopy(template._p)
    insert_point.addprevious(newp)
    from docx.text.paragraph import Paragraph
    np = Paragraph(newp, template._parent)
    np.runs[0].text = f"[{k}] "
    np.runs[1].text = text
    for r in np.runs[2:]:
        r._element.getparent().remove(r._element)

doc.save(PATH)
print("saved; abstract words =", wc, "| references =", len(refs)+19)
