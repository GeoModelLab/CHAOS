"""Site typology from per-ring index trajectories, as in the paper: for each index, 0-1 scaling per site, PCA on the
sites x rings matrix (centred, unscaled), k-means on PC1-PC2 with k chosen by mean silhouette (k = 2..5, smallest k
with the highest value); sites are then compared by the share of indices on which they fall in the same cluster and
grouped with Ward's method."""
import numpy as np, pandas as pd
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, silhouette_score
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

INDICES = ["rms", "aci", "Ht", "SFM", "Hf", "zcr"]

def _n01(v):
    v = np.asarray(v, float); r = np.nanmax(v) - np.nanmin(v)
    return np.zeros_like(v) if r < 1e-9 else (v - np.nanmin(v)) / r

def index_partition(per_ring, index, k_range=(2, 3, 4, 5), seed=42, fixed_k=None):
    w = (per_ring.assign(v=per_ring.groupby("site")[index].transform(_n01))
         .pivot(index="site", columns="second", values="v").sort_index())
    pcs = PCA(n_components=2, random_state=seed).fit(np.nan_to_num(w.values)); sc = pcs.transform(np.nan_to_num(w.values))
    best = None
    for k in ([fixed_k] if fixed_k else k_range):
        if k >= len(w): continue
        lab = KMeans(n_clusters=k, n_init=50, random_state=seed).fit_predict(sc); s = silhouette_score(sc, lab)
        if best is None or s > best[2] + 1e-9: best = (k, lab, s)
    return {"sites": list(w.index), "labels": best[1], "k": best[0], "silhouette": float(best[2]),
            "scores": sc, "explained": pcs.explained_variance_ratio_}

def typology(per_ring, indices=INDICES, groups=4, fixed_k=2):
    """fixed_k=2 is what the published figures use; pass fixed_k=None to choose k per index by silhouette."""
    parts = {m: index_partition(per_ring, m, fixed_k=fixed_k) for m in indices}; sites = parts[indices[0]]["sites"]
    lab = np.column_stack([parts[m]["labels"] for m in indices]); n = len(sites)
    sim = np.array([[np.mean(lab[i] == lab[j]) for j in range(n)] for i in range(n)])
    z = linkage(squareform(1 - sim, checks=False), method="ward"); grp = fcluster(z, t=groups, criterion="maxclust")
    pair = {(a, b): adjusted_rand_score(parts[a]["labels"], parts[b]["labels"]) for i, a in enumerate(indices) for b in indices[i + 1:]}
    return {"sites": sites, "groups": grp, "parts": parts, "pairwise_ari": pair,
            "median_abs_ari": float(np.median(np.abs(list(pair.values())))), "linkage": z}

def classical_partition(standard_metrics, sites, k=3, seed=42):
    """k-means (k=3) on the standardised EVI, GPP and RECO transition dates, the recipe that returns the
    acoustic-versus-classical ARI reported in the paper."""
    cols = ["SGS", "MAT", "SEN", "EGS"] + [c + s for s in ("gpp", "reco") for c in ("SGS", "MAT", "SEN", "EGS")]
    x = standard_metrics.set_index("site").loc[sites, cols].astype(float); x = (x - x.mean()) / x.std()
    return KMeans(n_clusters=k, n_init=200, random_state=seed).fit_predict(x.values)

def groups_as_sets(sites, grp):
    return sorted([sorted(s for s, g in zip(sites, grp) if g == gg) for gg in sorted(set(grp))])
