import pandas as pd, numpy as np, re, os
raw='data/raw/depmap'; out='results/tables'; os.makedirs(out,exist_ok=True)
model=pd.read_csv(f'{raw}/Model.csv')
core=['KIF20A','TIMP1','CAPG','HOTAIR','STEAP3','GALNT14','GLS2']
ferro=['SLC7A11','GPX4','ACSL4','FTH1','HMOX1','SLC40A1','FTL','TFRC']
# load gene effect all columns
print('reading gene effect...')
ge=pd.read_csv(f'{raw}/CRISPRGeneEffect.csv',index_col=0)
ge.index.name='ModelID'
ge=ge.reset_index()
print(ge.shape)
cols={s:next((c for c in ge.columns if re.match(rf'^{re.escape(s)} \(\d+\)$',c)),None) for s in core+ferro}
print(cols)
geo=ge[['ModelID']+[c for c in cols.values() if c]].rename(columns={c:c.split(' (')[0] for c in cols.values() if c})
mg=model.merge(geo,on='ModelID',how='inner')
glioma=mg[mg['OncotreePrimaryDisease'].eq('Diffuse Glioma')].copy()
gg=glioma[['ModelID','CellLineName','OncotreeSubtype']+[s for s in core+ferro if s in glioma.columns]]
gg.to_csv(f'{out}/depmap_diffuse_glioma_gene_effect.csv',index=False)
rows=[]
for s in core+ferro:
 if s not in mg.columns:
  rows.append({'symbol':s,'available':False}); continue
 v=mg[s].dropna(); vg=glioma[s].dropna()
 rows.append({'symbol':s,'class':'core' if s in core else 'ferroptosis_marker','available':True,
  'n_pancancer':len(v),'median_pancancer':v.median(),'pct_dep_pancancer':(v<-0.5).mean()*100,
  'n_glioma':len(vg),'median_glioma':vg.median(),'mean_glioma':vg.mean(),
  'pct<_0.5_glioma':(vg<-0.5).mean()*100,'pct<_1_glioma':(vg<-1.0).mean()*100,
  'n_strong_glioma':int((vg<-0.5).sum())})
pd.DataFrame(rows).to_csv(f'{out}/depmap_core_dependency_summary.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
# co-dependency across all lines (raw gene effect), using columns for core genes
res=[]
for s in core:
 if s not in mg.columns: continue
 v=mg[s]
 mask=v.notna()
 x=v[mask].values
 for c in ge.columns[1:]:
  y=ge.loc[mask,c].values
  if not np.isfinite(y).all(): 
   ok=np.isfinite(y)&np.isfinite(x); xx=x[ok]; yy=y[ok]
  else: xx=x; yy=y
  if len(xx)<100 or np.std(xx)==0 or np.std(yy)==0: continue
  r=np.corrcoef(xx,yy)[0,1]
  res.append({'core_gene':s,'partner':c.split(' (')[0],'partner_col':c,'spearman_r':r,'n':len(xx)})
r=pd.DataFrame(res).sort_values(['core_gene','spearman_r'],ascending=[True,False])
# top 25 positive & negative per core
r['rank_pos']=r.groupby('core_gene')['spearman_r'].rank(ascending=False,method='first')
r['rank_neg']=r.groupby('core_gene')['spearman_r'].rank(ascending=True,method='first')
r[(r['rank_pos']<=25)|(r['rank_neg']<=25)].to_csv(f'{out}/depmap_core_codependency_top25.csv',index=False)
print(r.sort_values(['core_gene','spearman_r'],ascending=[True,False]).head(20).to_string(index=False))
