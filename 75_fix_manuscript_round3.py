from docx import Document
from docx.shared import Pt
from copy import deepcopy

MAIN='论文完整投稿稿.docx'
DOCS=['论文完整投稿稿.docx','论文Methods与Results草稿.docx','论文Introduction与Discussion草稿.docx']

abstract = {
'Background:': 'Glioma remains largely incurable, and ferroptosis-related prognostic signatures are often derived from single cohorts without orthogonal evaluation. We aimed to construct a FerrDb-derived prognostic model and characterize the cellular origin and stress responses of its component genes.',
'Methods:': 'We integrated TCGA-LGG/GBM (n = 658), two CGGA cohorts (n = 222 and 404), six Gene Expression Omnibus cohorts, FerrDb v2 (564 genes), two single-cell datasets, perturbation and radiotherapy-resistance datasets, and DepMap/CPTAC resources. Differential expression, weighted gene co-expression network analysis, three-way intersection, three machine-learning algorithms with stability assessment, Cox modelling, external validation, calibration and decision-curve analysis, clinical and molecular adjustment, immune deconvolution, single-cell analysis, drug-sensitivity prediction and cell-cell communication analysis were performed.',
'Results:': 'From 1,626 high-confidence differentially expressed genes, 221 WGCNA hub genes and 564 FerrDb genes, we obtained a 41-gene candidate list (40 evaluable in TCGA); seven core genes were selected and backward selection yielded a six-gene score (KIF20A, CAPG, TIMP1, GLS2, HOTAIR and GALNT14). In TCGA, the score predicted overall survival (C-index 0.857; time-dependent AUC 0.899, 0.936 and 0.873 at 12, 36 and 60 months; bootstrap-optimized C-index 0.854) and added modest discrimination beyond clinical variables (ΔC 0.030). In five external cohorts, the C-index was 0.753 and 0.717 in the two CGGA cohorts, 0.709 in GSE16011, 0.628 in GSE83300 and 0.548 in GSE13041, with limited performance within GBM (C-index 0.614). The score remained associated with survival after adjustment for age, grade and, where available, IDH, 1p/19q and MGMT, though effect sizes were attenuated. It correlated with a proliferation comparator but outperformed it in TCGA (0.857 vs 0.703). Within malignant cells, the core-gene score correlated with the FerrDb gene-set score (rho 0.486 in GSE84465; 0.246 in GSE131928 excluding core genes). Component genes were heterogeneous in origin (HOTAIR and KIF20A predominantly malignant; CAPG and TIMP1 myeloid/stromal), and KIF20A showed CRISPR dependency in 62.5% of diffuse glioma lines.',
'Conclusions:': 'This FerrDb-derived, predominantly LGG-oriented score provides modest prognostic information beyond clinical and molecular variables. The component genes are biologically heterogeneous, and the model should be considered hypothesis-generating pending functional validation.'
}
repls = [
 ('to 0.78–1.24 across cohorts and time points', 'to 1.02–1.24 across cohorts and time points'),
 ('to 0.78-1.24 across cohorts and time points', 'to 1.02-1.24 across cohorts and time points'),
 ('an cohort-specific', 'a cohort-specific'),
 ('an cohort-specific baseline-hazard', 'a cohort-specific baseline-hazard'),
 ('(O/E 1.68 and 1.52)', '(O/E 1.68 and 1.51)'),
 ('were 0.73 and 0.59 (ln HR per SD)', 'were 0.74 and 0.59 (ln HR per SD)'),
 ('Discrimination and calibration both improved with longer follow-up, and these properties should be explicitly reported in future validation studies.',
  'O/E ratios approached unity with longer follow-up, whereas discrimination did not improve monotonically (time-dependent AUC 0.899, 0.936 and 0.873 at 12, 36 and 60 months). These properties should be explicitly reported in future validation studies.'),
 ('A five-gene score (HOTAIR unavailable in CGGA, GPL96, GPL6480 and GPL8542)',
  'A five-gene score (HOTAIR unavailable in CGGA, GPL96 and GPL8542; GSE83300 used the six-gene score)'),
 ('yielded 41 candidate genes (Fig. 3A).', 'yielded a 41-gene candidate list (40 evaluable in TCGA; PIEZO1 absent) (Fig. 3A).'),
 ('Cox coefficients of the cohort-standardized risk score of 0.74 (CGGA325) and 0.59 (CGGA693; ln HR per SD)',
  'Cox coefficients of the cohort-standardized risk score of 0.74 (CGGA325) and 0.59 (CGGA693; ln HR per SD)'),
]

def set_single(p, text):
    if not p.runs:
        p.add_run(text); return
    r=p.runs[0]
    r.text=text
    for rr in p.runs[1:]:
        rr.text=''

def apply_replacements(doc):
    n=0
    for p in doc.paragraphs:
        t0=p.text
        t=t0
        for a,b in repls:
            if a in t:
                t=t.replace(a,b)
        if t!=t0:
            set_single(p,t); n+=1
    return n

# Abstract rewrite in main
d=Document(MAIN)
for p in d.paragraphs:
    for label, body in abstract.items():
        if p.text.startswith(label):
            # preserve formatting: first run bold label, second run body
            if len(p.runs)>=2:
                p.runs[0].text=label
                p.runs[1].text=' '+body
                for rr in p.runs[2:]: rr.text=''
            else:
                p.text=label+' '+body
            break
n=apply_replacements(d)
d.save(MAIN)
print('main replacements:',n)

for f in DOCS[1:]:
    d=Document(f)
    n=apply_replacements(d)
    d.save(f)
    print(f,'replacements:',n)
