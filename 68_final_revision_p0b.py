from docx import Document

REPL = [
 ("bootstrap stability assessment", "subsampling stability assessment"),
 ("bootstrap stability selection", "subsampling stability selection"),
 ("bootstrap was not counted as a fourth algorithm", "subsampling was not counted as a fourth algorithm"),
 ("bootstrap frequency ≥ 0.6", "selection frequency ≥ 0.6"),
 ("bootstrap frequency >= 0.6", "selection frequency >= 0.6"),
 ("bootstrap frequency below 0.6", "selection frequency below 0.6"),
 ("bootstrap-selected genes", "subsampling-selected genes"),
 ("100 bootstrap resamples (80% of patients each)", "100 subsampling iterations (80% of patients per iteration, without replacement)"),
 ("Model-level optimism and stability: 1,000 bootstrap resamples refitted the reduced selection pipeline, and LASSO bootstrap selection frequencies and alternative algorithm-voting rules were evaluated", "Model-level optimism and stability: 1,000 bootstrap resamples were used to estimate optimism for the fixed six-gene model (genes fixed; coefficients re-estimated), and LASSO subsampling selection frequencies and alternative algorithm-voting rules were evaluated"),
 ("Model-level optimism and stability: 1,000 bootstrap resamples refitted the reduced selection pipeline, and LASSO bootstrap selection frequencies and alternative algorithm-voting rules were evaluated", "Model-level optimism and stability: 1,000 bootstrap resamples were used to estimate optimism for the fixed six-gene model (genes fixed; coefficients re-estimated), and LASSO subsampling selection frequencies and alternative algorithm-voting rules were evaluated"),
 ("and LASSO bootstrap selection frequencies", "and LASSO subsampling selection frequencies"),
 ("100 bootstrap resamples", "100 subsampling iterations (80% of patients, without replacement)"),
 ("The score predicted overall survival in the TCGA training cohort (C-index 0.857; 12-, 36- and 60-month AUCs 0.899, 0.936 and 0.873; bootstrap optimism-corrected C-index 0.854)", "The score predicted overall survival in the TCGA training cohort (C-index 0.857; 12-, 36- and 60-month AUCs 0.899, 0.936 and 0.873; bootstrap optimism-corrected C-index 0.854 for the fixed six-gene model)"),
]

def replace_in_para(p, old, new):
    if old not in p.text: return False
    if len(p.runs) == 0:
        p.add_run(p.text.replace(old, new))
    else:
        txt = p.text.replace(old, new)
        p.runs[0].text = txt
        for r in p.runs[1:]: r.text = ""
    return True

for fn in ["论文完整投稿稿.docx", "论文Methods与Results草稿.docx", "论文Introduction与Discussion草稿.docx"]:
    d = Document(fn); n=0
    for old,new in REPL:
        for p in d.paragraphs:
            if replace_in_para(p,old,new): n+=1
        for t in d.tables:
            for row in t.rows:
                for cell in row.cells:
                    for p in cell.paragraphs:
                        if replace_in_para(p,old,new): n+=1
    d.save(fn); print(fn,n)
