import sys,os,json,shutil,subprocess,numpy as np,pandas as pd
HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,'..','..','..')); sys.path.insert(0,os.path.join(HERE,'..'))
import chaos_indices as ci, run_analysis as ra
from sklearn.metrics import adjusted_rand_score as ari
V=json.load(open('variants.json')); os.makedirs('out',exist_ok=True)
A=json.load(open(os.path.join(REPO,'output','revision','reference_render.json')))
for v in V:
    o=f"out/{v['name']}"
    if os.path.exists(o+'.json') or not os.path.exists(f"wav/{v['name']}/US-WCr.wav"): continue
    ci.BANDS={k:tuple(b) for k,b in v['bands'].items()}; ci.acoustic_complexity.__defaults__=(float(v['aci']),0.0,0.2,512)
    res,pr=ra.analyse(f"wav/{v['name']}",REPO); pr.to_csv(o+'_per_ring.csv',index=False); json.dump(res,open(o+'.json','w'))
    shutil.rmtree(f"wav/{v['name']}"); print('analysed',v['name'],flush=True)
