"""How stable are the per-index partitions and the four-group typology?  Two perturbations of the per-ring table:
(a) leave one ring out (60 variants), (b) leave one site out (15 variants, ARI on the 14 shared sites)."""
import sys, numpy as np, pandas as pd
from sklearn.metrics import adjusted_rand_score as ARI
from chaos_typology import typology, INDICES

def stability(pr):
    base = typology(pr); sites = base["sites"]; out = {"ring": {m: [] for m in INDICES + ["groups"]}, "site": {m: [] for m in INDICES + ["groups"]}}
    for r in sorted(pr.second.unique()):
        t = typology(pr[pr.second != r])
        for m in INDICES: out["ring"][m].append(ARI(base["parts"][m]["labels"], t["parts"][m]["labels"]))
        out["ring"]["groups"].append(ARI(base["groups"], t["groups"]))
    for s in sites:
        t = typology(pr[pr.site != s]); keep = [i for i, q in enumerate(sites) if q != s]
        for m in INDICES: out["site"][m].append(ARI(base["parts"][m]["labels"][keep], t["parts"][m]["labels"]))
        out["site"]["groups"].append(ARI(np.array(base["groups"])[keep], t["groups"]))
    return out

if __name__ == "__main__":
    pr = pd.read_csv(sys.argv[1]); st = stability(pr)
    for kind, n in (("ring", "leave one ring out"), ("site", "leave one site out")):
        print(n + ": share of variants with an identical result / median ARI")
        for m in INDICES + ["groups"]:
            v = np.array(st[kind][m]); print(f"   {m:7} {np.mean(v > 0.999):5.0%}   {np.median(v):.2f}   min {v.min():.2f}")
