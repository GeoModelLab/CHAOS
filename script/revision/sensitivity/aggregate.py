import json,glob,os,numpy as np,pandas as pd
from sklearn.metrics import adjusted_rand_score as ari
REPO=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..')); A=json.load(open(os.path.join(REPO,'output','revision','reference_render.json'))); V=json.load(open('variants.json')); rows=[]
early={'DK-Sor','FR-Fon','US-MMS','US-Moz'}
for v in V:
    f=f"out/{v['name']}.json"
    if not os.path.exists(f): continue
    r=json.load(open(f)); d={'variant':v['name'],'family':v['family']}
    for k in ('GPP','RECO','EVI'): d['fid_'+k]=r['fidelity_per_ring'].get(k)
    d['med_abs_ARI']=r['median_abs_ari']; d['ARI_groups_vs_paper']=ari(A['_groups_vec'],r['_groups_vec'])
    for m in A['_parts']: d['ARI_'+m]=ari(A['_parts'][m],r['_parts'][m])
    g=dict(zip(r['_sites'],r['_groups_vec'])); d['early_group_together']=len({g[s] for s in early})==1
    d['PC1']=r['phase_pca_explained'][0]; d['peaks']=''.join(r['index_peaks_in'][m][:2] for m in ('rms','SFM','Hf','aci','Ht','zcr'))
    dep=f"out/departures_{v['name']}.csv"  # from sonified_dates_phenofit.R run on out/<name>_per_ring.csv
    if os.path.exists(dep):
        q=pd.read_csv(dep); q=q[q.driver=='EVI'].set_index('phase')
        for ph in ('SGS','MAT','SEN','EGS'): d[ph+'_EVI']=q.loc[ph,'median']; d[ph+'_npos']=f"{int(q.loc[ph,'n_pos'])}/{int(q.loc[ph,'n'])}"
        q2=pd.read_csv(dep); 
        for dr in ('GPP','RECO'): d['MAT_'+dr]=q2[(q2.driver==dr)&(q2.phase=='MAT')]['median'].iloc[0]
    rows.append(d)
T=pd.DataFrame(rows); T.to_csv('sensitivity_table.csv',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_columns',40)
print(T[['variant','fid_GPP','fid_RECO','fid_EVI','MAT_EVI','MAT_npos','SEN_EVI','SEN_npos','med_abs_ARI','ARI_rms','ARI_SFM','ARI_groups_vs_paper','early_group_together','peaks']].round(2).to_string())
