import urllib.request, urllib.parse, json, os
import pandas as pd
base="https://www.cbioportal.org/api"
def get_json(path):
    return json.loads(urllib.request.urlopen(base+path, timeout=90).read())
outdir="data/raw/cptac_gbm"
os.makedirs(outdir, exist_ok=True)
genes={
 'HOTAIR':100124700,'KIF20A':10112,'TIMP1':7076,'CAPG':822,'STEAP3':55240,'GALNT14':79623,'GLS2':27165,
 'SLC7A11':23657,'GPX4':2879,'ACSL4':2182,'FTH1':2495,'HMOX1':3162,'SLC40A1':30061,'FTL':2512,'TFRC':7037
}
# clinical data
clin=get_json("/studies/gbm_cptac_2021/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY")
df=pd.DataFrame(clin).pivot(index='patientId', columns='clinicalAttributeId', values='value')
df.to_csv(f"{outdir}/cptac_gbm_clinical_raw.csv")
# molecular data per gene
def fetch_profile(pid, entrez):
    out=[]
    page=0
    while True:
        path=f"/molecular-profiles/{pid}/molecular-data?sampleListId=gbm_cptac_2021_all&entrezGeneId={entrez}&pageSize=1000&pageNumber={page}"
        try: j=get_json(path)
        except Exception as e:
            break
        if not j: break
        out.extend(j)
        if len(j)<1000: break
        page+=1
    return out
records=[]
for sym,eid in genes.items():
    for prof in ['gbm_cptac_2021_protein_quantification','gbm_cptac_2021_mrna']:
        js=fetch_profile(prof,eid)
        for r in js:
            records.append({'symbol':sym,'entrez':eid,'profile':prof,'sampleId':r['sampleId'],'patientId':r['patientId'],'value':r['value']})
        print(sym,prof,len(js))
pd.DataFrame(records).to_csv(f"{outdir}/cptac_gbm_genes_long.csv", index=False)
# samples
samples=get_json("/studies/gbm_cptac_2021/samples")
pd.DataFrame(samples).to_csv(f"{outdir}/cptac_gbm_samples.csv", index=False)
print("saved", outdir)
