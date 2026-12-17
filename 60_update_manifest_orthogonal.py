import pandas as pd
p="results/tables/numbers_manifest.csv"
d=pd.read_csv(p)
rows=[
 dict(key="depmap_kif20a_dependency_fraction",value=0.625,display="62.5%",unit="fraction of 72 diffuse glioma lines with Chronos < -0.5",n=72,events="",source_file="depmap_core_dependency_summary.csv",source_column="",generated_by="scripts/54_depmap_cptac_analysis.R",notes="KIF20A; STEAP3/GLS2=1.4% each; GPX4=88.9%, FTH1=66.7%, TFRC=26.4%"),
 dict(key="cptac_mrna6_HR_perSD",value=1.37,display="1.37",unit="HR per SD",n=80,events=56,source_file="cptac_risk_score_validation.csv",source_column="",generated_by="scripts/54_depmap_cptac_analysis.R",notes="P=0.014; C=0.583; log-rank P=0.0043; adjusted HR 1.37 (1.03-1.77) P=0.028"),
 dict(key="cptac_protein4_HR_perSD",value=1.09,display="1.09",unit="HR per SD",n=87,events="",source_file="cptac_risk_score_validation.csv",source_column="",generated_by="scripts/54_depmap_cptac_analysis.R",notes="P=0.48; median-split P=0.36"),
 dict(key="gse236253_DEG_FDR005",value=6707,display="6,707",unit="genes",n=6,events="",source_file="GSE236253_U87_erastin_DESeq2.csv",source_column="",generated_by="scripts/53_gse236253_erastin_analysis.R",notes="3,288 up; 3,419 down; KIF20A log2FC -4.35; STEAP3 -1.13; CAPG -0.32; GLS2 -1.24; TIMP1 +0.64; HOTAIR +2.09 FDR 0.32"),
 dict(key="depmap_lines",value=72,display="72",unit="diffuse glioma cell lines",n=72,events="",source_file="depmap_core_dependency_summary.csv",source_column="",generated_by="scripts/54_depmap_cptac_analysis.R",notes="DepMap 24Q4 Chronos"),
]
d=d[~d['key'].isin([r['key'] for r in rows])]
d=pd.concat([d,pd.DataFrame(rows)],ignore_index=True)
d.to_csv(p,index=False)
print('manifest rows',len(d))
