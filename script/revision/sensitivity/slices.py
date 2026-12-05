import sys,glob,os,numpy as np,pandas as pd
HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,'..','..','..')); sys.path.insert(0,os.path.join(HERE,'..'))
import chaos_indices as ci
from chaos_typology import typology,INDICES
from sklearn.metrics import adjusted_rand_score as ari
W=os.path.join(REPO,'data','wav'); res={}
def table(n):
    fr=[]
    for f in sorted(glob.glob(W+'/*.wav')):
        x,sr=ci.read_wav(f); L=len(x)//n
        for r in range(n): 
            d=ci.ring_indices(x[r*L:(r+1)*L],sr); fr.append(dict(site=os.path.basename(f)[:-4],second=r+1,**d))
    return pd.DataFrame(fr)
base=None
for n in (60,30,45,90,120):
    t=typology(table(n)); res[n]=t
    if n==60: base=t; continue
    print(n,'slices: medARI %.2f'%t['median_abs_ari'],'groups ARI vs 60: %.2f'%ari(base['groups'],t['groups']),' '.join('%s %.2f'%(m,ari(base['parts'][m]['labels'],t['parts'][m]['labels'])) for m in INDICES),flush=True)
