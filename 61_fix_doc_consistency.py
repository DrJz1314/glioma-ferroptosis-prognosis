#!/usr/bin/env python3
"""Fix inconsistencies in final docs after orthogonal validation and drug counts."""
from docx import Document
import re

def replace_in_para(p, old, new):
    full = ''.join(r.text for r in p.runs)
    if old not in full:
        return 0
    new_full = full.replace(old, new)
    p.runs[0].text = new_full
    for r in p.runs[1:]:
        r.text = ''
    return 1

def apply_replacements(doc, repls):
    n=0
    for p in doc.paragraphs:
        for old,new in repls:
            n += replace_in_para(p, old, new)
    return n

# --- main manuscript and Methods draft fixes ---
common = [
 ("(KIF20A, TIMP1, CAPG and STEAP3 protein abundances standardised with TCGA training parameters)",
  "(KIF20A, TIMP1, CAPG and GLS2 protein abundances standardized within the CPTAC cohort to zero mean and unit variance before applying the frozen TCGA coefficients; absolute risk was not compared across cohorts)"),
 ("(KIF20A, TIMP1, CAPG and STEAP3 protein abundances, standardized with TCGA training parameters)",
  "(KIF20A, TIMP1, CAPG and GLS2 protein abundances, standardized within the CPTAC cohort to zero mean and unit variance before applying the frozen TCGA coefficients; absolute risk was not compared across cohorts)"),
 ("Among 198 drugs, predicted IC50 differed between risk groups for 160 drugs after BH correction (95 drugs more sensitive and 103 drugs more resistant in the high-risk group)",
  "Among 198 drugs, predicted IC50 differed between risk groups for 160 drugs after BH correction; among these, 72 were predicted to be more sensitive and 88 more resistant in the high-risk group (across all 198 drugs, the directional counts were 95 and 103)"),
 ("adjusted for age, sex and grade HR 1.47, P = 0.011",
  "adjusted for age and sex HR 1.47, 95% CI 1.09-1.97, P = 0.011"),
]

main_repls = common + [
 ("The six-gene mRNA risk score was associated with overall survival in 80 patients (HR per SD 1.37, 95% CI 1.07-1.77, P = 0.014; C-index 0.583; median-split log-rank P = 0.0043; adjusted for age and sex HR 1.47, 95% CI 1.09-1.97, P = 0.011; Fig. 9C).",
  "The six-gene mRNA risk score was associated with overall survival in 80 patients (HR per SD 1.37, 95% CI 1.07-1.77, P = 0.014; C-index 0.583; median-split log-rank P = 0.0043; adjusted for age and sex HR 1.47, 95% CI 1.09-1.97, P = 0.011; Fig. 9C)."),
]

draft_repls = common + [
 ("The six-gene mRNA risk score was associated with overall survival in 80 patients (HR per SD 1.37, 95% CI 1.07-1.77, P = 0.014; C-index 0.583; median-split log-rank P = 0.0043; adjusted for age, sex and grade HR 1.37, 95% CI 1.03-1.77, P = 0.028; median-split P = 0.059; Fig. 9C; Fig. S10C), whereas the four-protein proxy was not associated with survival (n = 87, HR 1.09, 95% CI 0.86-1.39, P = 0.48; median-split P = 0.36; Fig. S10D).",
  "The six-gene mRNA risk score was associated with overall survival in 80 patients (HR per SD 1.37, 95% CI 1.07-1.77, P = 0.014; C-index 0.583; median-split log-rank P = 0.0043; adjusted for age and sex HR 1.47, 95% CI 1.09-1.97, P = 0.011; Fig. 9C). The five-gene score excluding HOTAIR was borderline (n = 96; HR 1.33, 95% CI 1.03-1.71, P = 0.028; median-split P = 0.059; Fig. S10C), whereas the four-protein proxy was not associated with survival (n = 87, HR 1.09, 95% CI 0.86-1.39, P = 0.48; median-split P = 0.36; Fig. S10D)."),
]

# fix main
d=Document('论文完整投稿稿.docx')
n=apply_replacements(d, main_repls)
d.save('论文完整投稿稿.docx')
print('main replacements', n)

# fix draft and remove duplicated 2.17 / 3.9 blocks
d=Document('论文Methods与Results草稿.docx')
n=apply_replacements(d, draft_repls)
print('draft replacements', n)

def remove_duplicate_block(doc, heading_prefix):
    ps=doc.paragraphs
    idxs=[i for i,p in enumerate(ps) if p.text.strip().startswith(heading_prefix)]
    if len(idxs) < 2:
        return False
    i=idxs[1]
    # remove from blank before heading (if any) or heading until just before next major heading (二、/三、/四、)
    start=i
    if start>0 and not ps[start-1].text.strip():
        start-=1
    end=i+1
    while end < len(ps) and not ps[end].text.strip().startswith(('二、','三、','四、','五、')):
        end+=1
    # remove range [start,end)
    for j in range(end-1, start-1, -1):
        el=ps[j]._element
        el.getparent().remove(el)
    return True

for h in ['2.17 Orthogonal validation','3.9 Orthogonal validation']:
    print('dedupe', h, remove_duplicate_block(d, h))
d.save('论文Methods与Results草稿.docx')

# patch README line
s=open('README.md',encoding='utf-8').read()
s=s.replace('其中 95 种"高风险更敏感"、103 种"高风险更耐药"', '其中 72 种"高风险更敏感"、88 种"高风险更耐药"（全 198 种药的方向计数为 95/103）')
open('README.md','w',encoding='utf-8').write(s)

# patch source patch scripts for reproducibility
for fn, subs in {
 'scripts/58_patch_main_manuscript_orthogonal.py': [
   ('KIF20A, TIMP1, CAPG and STEAP3 protein abundances standardised with TCGA training parameters','KIF20A, TIMP1, CAPG and GLS2 protein abundances standardized within the CPTAC cohort to zero mean and unit variance before applying the frozen TCGA coefficients; absolute risk was not compared across cohorts'),
   ('95 drugs more sensitive and 103 drugs more resistant in the high-risk group','72 drugs more sensitive and 88 drugs more resistant in the high-risk group (across all 198 drugs, directional counts were 95 and 103)'),
   ('adjusted for age, sex and grade HR 1.47, P = 0.011','adjusted for age and sex HR 1.47, 95% CI 1.09-1.97, P = 0.011'),
 ],
 'scripts/59_patch_draft_docs_orthogonal.py': [
   ('KIF20A, TIMP1, CAPG and STEAP3 protein abundances, standardized with TCGA training parameters','KIF20A, TIMP1, CAPG and GLS2 protein abundances, standardized within the CPTAC cohort to zero mean and unit variance before applying the frozen TCGA coefficients; absolute risk was not compared across cohorts'),
   ('95 drugs more sensitive and 103 drugs more resistant in the high-risk group','72 drugs more sensitive and 88 drugs more resistant in the high-risk group (across all 198 drugs, directional counts were 95 and 103)'),
   ('adjusted for age, sex and grade HR 1.37, 95% CI 1.03-1.77, P = 0.028; median-split P = 0.059; Fig. 9C; Fig. S10C), whereas the four-protein proxy was not associated with survival (n = 87, HR 1.09, 95% CI 0.86-1.39, P = 0.48; median-split P = 0.36; Fig. S10D).','adjusted for age and sex HR 1.47, 95% CI 1.09-1.97, P = 0.011; Fig. 9C). The five-gene score excluding HOTAIR was borderline (n = 96; HR 1.33, 95% CI 1.03-1.71, P = 0.028; median-split P = 0.059; Fig. S10C), whereas the four-protein proxy was not associated with survival (n = 87, HR 1.09, 95% CI 0.86-1.39, P = 0.48; median-split P = 0.36; Fig. S10D).'),
 ]}.items():
    t=open(fn,encoding='utf-8').read()
    for a,b in subs:
        if a not in t: print('WARN source string not found', fn, a[:60])
        t=t.replace(a,b)
    open(fn,'w',encoding='utf-8').write(t)
print('done')
