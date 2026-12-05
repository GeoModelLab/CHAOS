#!/usr/bin/env python3
# Reproduce the CHAOS acoustic typology from per_second_metrics.csv (exact recipe
# from Figure_5/6/7.R), validate against known anchors, then benchmark a direct
# multivariate analysis of the RAW variables (R1 MC1 / R2 L235).
import numpy as np, pandas as pd, sys
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score as ARI
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

import os
REPO=os.environ.get("CHAOS_REPO", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
METS=["rms","aci","Ht","SFM","Hf","zcr"]
SEED=42
np.random.seed(SEED)

def norm01(x):
    x=np.asarray(x,float); r=np.nanmax(x)-np.nanmin(x)
    return x*0 if r<1e-9 else (x-np.nanmin(x))/r

def per_index_partition(pr, m, k=2, n_init=100):
    """site x 60 matrix of per-site norm01(m), PCA(center,no-scale) -> PC1-2 -> kmeans k."""
    W=(pr.assign(v=pr.groupby("site")[m].transform(norm01))
         .pivot(index="site", columns="second", values="v").sort_index())
    sites=W.index.to_list(); M=np.array(W.values,float); M[~np.isfinite(M)]=0.0
    sc=PCA(n_components=2, random_state=SEED).fit_transform(M)            # centered, unscaled
    lab=KMeans(n_clusters=k, n_init=n_init, random_state=SEED).fit_predict(sc)
    return sites, lab

def typology_groups(partitions, sites, k=4):
    """partitions: dict index->labels(array aligned to sites). Build similarity = mean label match,
       Ward.D2 on (1-sim), cut k."""
    n=len(sites); L=np.column_stack([partitions[m] for m in METS])   # n x 6 cluster ids
    sim=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            sim[i,j]=np.mean(L[i]==L[j])
    D=1-sim; np.fill_diagonal(D,0.0)
    Z=linkage(squareform(D, checks=False), method="ward")
    grp=fcluster(Z, t=k, criterion="maxclust")
    return grp, L, sim

# ---------- load ----------
pr=pd.read_csv(f"{REPO}/output/per_second_metrics.csv")
sm=pd.read_csv(f"{REPO}/output/standard_metrics.csv")
sites_ref=sorted(pr.site.unique())

# ---------- acoustic per-index partitions ----------
parts={}; 
for m in METS:
    s,lab=per_index_partition(pr,m)
    assert s==sites_ref
    parts[m]=lab
grp_ac, Lac, sim_ac = typology_groups(parts, sites_ref, k=4)

print("="*78); print("STEP 0 — REPRODUCE ACOUSTIC TYPOLOGY & VALIDATE"); print("="*78)
def groups_dict(sites,grp):
    d={}
    for s,g in zip(sites,grp): d.setdefault(int(g),[]).append(s)
    return {g:sorted(v) for g,v in sorted(d.items())}
g_ac=groups_dict(sites_ref,grp_ac)
print("\nAcoustic 4 groups (reproduced):")
for g,v in g_ac.items(): print(f"  group {g} (n={len(v)}): {', '.join(v)}")

expected=[{"DK-Sor","FR-Fon","US-MMS","US-Moz"},
          {"US-Bar","US-Ha1","US-Pfa","US-UMB","US-UMd"},
          {"IT-Col","JP-Api","JP-Tak","US-WCr"},
          {"CA-Oas","JP-Spp"}]
got=[set(v) for v in g_ac.values()]
match=sum(1 for e in expected if e in got)
print(f"\n  >> matches paper's 4 groups exactly: {match}/4")

# RMS 'early risers' anchor
rms_part=parts["rms"]
cl_sets={c:set(np.array(sites_ref)[rms_part==c]) for c in np.unique(rms_part)}
early={"DK-Sor","FR-Fon","US-MMS","US-Moz"}
rms_ok=any(v==early for v in cl_sets.values())
print(f"  >> RMS cluster = {{DK-Sor,FR-Fon,US-MMS,US-Moz}} (early risers): {rms_ok}")

# ---------- pairwise ARI among 6 indices (Table S1; target median 0.08) ----------
print("\nPairwise ARI among the six acoustic indices:")
pw=[]
for i in range(len(METS)):
    for j in range(i+1,len(METS)):
        a=ARI(parts[METS[i]],parts[METS[j]]); pw.append((METS[i],METS[j],a))
for a,b,v in pw: print(f"  {a:>4}-{b:<4} ARI={v:+.3f}")
print(f"  median |pairwise ARI| = {np.median([abs(v) for *_,v in pw]):.3f}  (paper: 0.08)")
rs=dict(((a,b),v) for a,b,v in pw)
def getpair(x,y): return rs.get((x,y),rs.get((y,x)))
print(f"  RMS-SFM={getpair('rms','SFM'):.3f} (paper 0.73) | RMS-ACI={getpair('rms','aci'):.3f} (paper 0.72)")

# ---------- classical phenology partition (EVI dates, kmeans k=3) ----------
def classical_partition(cols, method, k=3):
    X=sm.set_index("site").loc[sites_ref, cols].astype(float)
    X=(X-X.mean())/X.std()
    if method=="kmeans_raw":
        return KMeans(n_clusters=k,n_init=200,random_state=SEED).fit_predict(X.values)
    P=PCA(n_components=min(4,X.shape[1]),random_state=SEED).fit_transform(X.values)
    if method=="kmeans_pca":
        return KMeans(n_clusters=k,n_init=200,random_state=SEED).fit_predict(P)
    if method=="ward_pca":
        return fcluster(linkage(P,method="ward"),t=k,criterion="maxclust")
EVI4=["SGS","MAT","SEN","EGS"]
EGR12=["SGS","MAT","SEN","EGS","SGSgpp","MATgpp","SENgpp","EGSgpp","SGSreco","MATreco","SENreco","EGSreco"]
print("\nClassical phenology partition vs acoustic 4 groups (locating the paper's 0.315):")
best=None
for cols,cn in [(EVI4,"EVI dates"),(EGR12,"EVI+GPP+RECO dates")]:
    for meth in ["kmeans_raw","kmeans_pca","ward_pca"]:
        cl=classical_partition(cols,meth); a=ARI(grp_ac,cl)
        print(f"  {cn:<20} | {meth:<11} k=3 : ARI = {a:.3f}")
        if best is None or abs(a-0.315)<abs(best-0.315): best=a
print(f"  -> closest to paper's 0.315: ARI={best:.3f}  (all variants indicate WEAK concordance)")

print("\n"+"="*78); print("STEP 1 — DIRECT-MULTIVARIATE BENCHMARK ON RAW VARIABLES (R1 MC1 / R2 L235)")
print("="*78)
# Baselines use NO sonification. Question: does standard multivariate analysis of
# the raw EVI/GPP/RECO/NEE recover the CHAOS typology?  We hold the DOWNSTREAM
# pipeline identical where possible and compare partitions with ARI.

dd=pd.read_csv(f"{REPO}/output/daily_data.csv")

# --- Baseline B1: identical pipeline on the four RAW daily trajectories ---------
# For each raw variable, per-site norm01 daily series -> PCA -> kmeans k=2 ->
# 4-variable typology -> Ward k=4.  This is the direct analogue of CHAOS with the
# four raw variables replacing the six acoustic indices.
RAWV=["GPP","RECO","NEE","EVImean"]
dd2=dd.rename(columns={"doy":"second"}).copy()
raw_parts={}
for v in RAWV:
    s,lab=per_index_partition(dd2.rename(columns={v:"_"})[["site","second"]].assign(_=dd2[v]).rename(columns={"_":v}), v)
    assert s==sites_ref; raw_parts[v]=lab
# typology from 4 raw-variable partitions
nV=len(RAWV); n=len(sites_ref)
Lraw=np.column_stack([raw_parts[v] for v in RAWV])
simR=np.array([[np.mean(Lraw[i]==Lraw[j]) for j in range(n)] for i in range(n)])
ZR=linkage(squareform(1-simR,checks=False),method="ward"); grp_b1=fcluster(ZR,t=4,criterion="maxclust")
print("\nB1  identical pipeline on the 4 RAW daily trajectories (no sonification):")
for g,v in groups_dict(sites_ref,grp_b1).items(): print(f"    group {g}: {', '.join(v)}")
print(f"    ARI(B1, CHAOS acoustic) = {ARI(grp_ac,grp_b1):.3f}")
# pairwise independence among the 4 raw partitions
pwR=[ARI(raw_parts[RAWV[i]],raw_parts[RAWV[j]]) for i in range(nV) for j in range(i+1,nV)]
print(f"    median |pairwise ARI| among raw-variable partitions = {np.median(np.abs(pwR)):.3f}")

# --- Baseline B2: full multivariate feature set (phenology dates, all 4 vars) ---
# PCA + k-means (k=4) and Ward (k=4) on standardized classical features.
feat_cols=[c for c in sm.columns if c!="site"]
F=sm.set_index("site").loc[sites_ref, feat_cols].astype(float)
F=F.dropna(axis=1)                    # drop any all-NA
Fz=(F-F.mean())/F.std()
pcs=PCA(n_components=min(5,Fz.shape[1]),random_state=SEED).fit_transform(Fz.values)
for k in [4]:
    km=KMeans(n_clusters=k,n_init=100,random_state=SEED).fit_predict(pcs)
    ward=fcluster(linkage(pcs,method="ward"),t=k,criterion="maxclust")
    print(f"\nB2  full classical multivariate (phenodates+phenophase means, {Fz.shape[1]} feats) PCA->cluster k={k}:")
    print(f"    ARI(B2 kmeans, CHAOS) = {ARI(grp_ac,km):.3f} | ARI(B2 Ward, CHAOS) = {ARI(grp_ac,ward):.3f}")

# --- Baseline B3: raw-variable PCA on concatenated normalized trajectories ------
# Concatenate the 4 raw per-site-normalized daily trajectories (4x365) and
# cluster the sites directly (k=4).  A single pooled multivariate ordination.
mats=[]
for v in RAWV:
    W=(dd2.assign(_=dd2.groupby("site")[v].transform(norm01))
         .pivot(index="site",columns="second",values="_").sort_index())
    Wv=np.array(W.values,float); Wv[~np.isfinite(Wv)]=0; mats.append(Wv)
BIG=np.hstack(mats)   # 15 x (4*365)
pc=PCA(n_components=5,random_state=SEED).fit_transform(BIG)
kmB=KMeans(n_clusters=4,n_init=100,random_state=SEED).fit_predict(pc)
wardB=fcluster(linkage(pc,method="ward"),t=4,criterion="maxclust")
print(f"\nB3  pooled PCA on concatenated raw trajectories (4x365) -> cluster k=4:")
print(f"    ARI(B3 kmeans, CHAOS) = {ARI(grp_ac,kmB):.3f} | ARI(B3 Ward, CHAOS) = {ARI(grp_ac,wardB):.3f}")

# ---------- seed stability (rigour: results must not depend on kmeans init) -----
print("\n"+"="*78); print("SEED-STABILITY CHECK (20 seeds)"); print("="*78)
def acoustic_grp(seed):
    p={}
    for m in METS:
        W=(pr.assign(v=pr.groupby("site")[m].transform(norm01))
             .pivot(index="site",columns="second",values="v").sort_index())
        M=np.array(W.values,float); M[~np.isfinite(M)]=0
        sc=PCA(n_components=2,random_state=seed).fit_transform(M)
        p[m]=KMeans(n_clusters=2,n_init=50,random_state=seed).fit_predict(sc)
    L=np.column_stack([p[m] for m in METS]); n=len(sites_ref)
    sim=np.array([[np.mean(L[i]==L[j]) for j in range(n)] for i in range(n)])
    return fcluster(linkage(squareform(1-sim,checks=False),method="ward"),t=4,criterion="maxclust")
ref=acoustic_grp(SEED)
ar=[ARI(ref,acoustic_grp(s)) for s in range(20)]
print(f"  acoustic 4-group typology ARI vs seed42 over 20 seeds: mean={np.mean(ar):.3f} min={np.min(ar):.3f}  (1.0 = identical)")
b1=[ARI(acoustic_grp(s),grp_b1) for s in range(10)]
print(f"  ARI(B1 raw-pipeline, acoustic) over seeds: mean={np.mean(b1):.3f} sd={np.std(b1):.3f}")

print("\n"+"="*78); print("SUMMARY"); print("="*78)
print("If raw-variable baselines (B1–B3) recover the CHAOS 4-group typology with")
print("HIGH ARI -> CHAOS is mainly a re-representation (still useful, must say so).")
print("If LOW/MODERATE ARI -> CHAOS reorganises the information into structure not")
print("trivially obtained from direct per-variable analysis (supports R1/R2 reply).")
