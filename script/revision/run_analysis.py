"""Run the whole analysis on a folder of CHAOS WAV files (one per site, named <site>.wav) and compare with the paper."""
import sys, os, json, glob, numpy as np, pandas as pd
from scipy.stats import binomtest
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score
sys.path.insert(0, os.path.dirname(__file__))
from chaos_indices import soundscape_indices
from chaos_typology import typology, classical_partition, groups_as_sets, INDICES
from chaos_phenology import sonified_phenology, phenophase_of_rings, RING_DAYS

def analyse(wav_dir, repo):
    sites = sorted(os.path.basename(f)[:-4] for f in glob.glob(f"{wav_dir}/*.wav")); frames = []
    for s in sites:
        d = soundscape_indices(f"{wav_dir}/{s}.wav"); d.insert(0, "site", s); frames.append(d)
    pr = pd.concat(frames, ignore_index=True); res = {"n_sites": len(sites)}
    # 1 fidelity: band energy per ring against the ring mean of the source variable, both scaled 0-1 over all sites
    dd = pd.read_csv(f"{repo}/output/daily_data.csv"); dd["second"] = np.minimum(60, (dd.doy - 1) // RING_DAYS + 1).astype(int)
    src = dd.groupby(["site", "second"])[["GPPmean", "RECOmean", "NEEmean", "EVImean"]].mean().reset_index(); m = pr.merge(src, on=["site", "second"])
    n01 = lambda v: (v - np.nanmin(v)) / (np.nanmax(v) - np.nanmin(v)); fid = {}
    for k, col in (("GPP", "GPPmean"), ("RECO", "RECOmean"), ("EVI", "EVImean")):
        ok = m[col].notna(); fid[k] = float(np.corrcoef(n01(m["e_" + k.lower()][ok]), n01(m[col][ok]))[0, 1])
    ok = m["NEEmean"].notna(); fid["NEE"] = float(np.corrcoef(n01((m.e_reco - m.e_gpp)[ok]), n01(m["NEEmean"][ok]))[0, 1])
    ann = m.groupby("site").agg(g=("e_gpp", "sum"), G=("GPPmean", "sum"), r=("e_reco", "sum"), R=("RECOmean", "sum"), e=("e_evi", "sum"), E=("EVImean", "sum"))
    res["fidelity_per_ring"] = fid; res["fidelity_annual"] = {"GPP": float(np.corrcoef(ann.g, ann.G)[0, 1]), "RECO": float(np.corrcoef(ann.r, ann.R)[0, 1]), "EVI": float(np.corrcoef(ann.e, ann.E)[0, 1])}
    # 2 sonified phenology and its departure from the classical dates
    std = pd.read_csv(f"{repo}/output/standard_metrics.csv").set_index("site"); dates = {s: sonified_phenology(pr[pr.site == s].sort_values("second")["rms"].values) for s in sites}
    dep = {}
    for ph in ("SGS", "MAT", "SEN", "EGS"):
        for var, suf in (("EVI", ""), ("GPP", "gpp"), ("NEE", "nee"), ("RECO", "reco")):
            d = np.array([dates[s][ph] - std.loc[s, ph + suf] for s in sites]); pos = int((d > 0).sum()); neg = int((d < 0).sum())
            dep[f"{ph}_{var}"] = {"median_days": float(np.median(d)), "p_sign": float(binomtest(pos, pos + neg, 0.5).pvalue) if pos + neg else 1.0}
    res["phenology_departure"] = dep; res["sonified_dates"] = dates
    # 3 six indices across the sonified phenophases: PCA on the site x phenophase means (standardised)
    pr["phase"] = np.concatenate([phenophase_of_rings(dates[s]) for s in sites]); means = pr.groupby(["site", "phase"])[INDICES].mean()
    z = (means - means.mean()) / means.std(); pca = PCA(n_components=2).fit(z.values)
    res["phase_pca_explained"] = [float(v) for v in pca.explained_variance_ratio_]
    res["index_peaks_in"] = {m_: str(pr.groupby("phase")[m_].mean().idxmax()) for m_ in INDICES}
    # 4 typology
    t = typology(pr); res["groups"] = groups_as_sets(t["sites"], t["groups"]); res["median_abs_ari"] = t["median_abs_ari"]
    res["ari_rms_sfm"] = float(t["pairwise_ari"][("rms", "SFM")]); res["ari_rms_aci"] = float(t["pairwise_ari"][("rms", "aci")])
    res["ari_vs_classical"] = float(adjusted_rand_score(t["groups"], classical_partition(pd.read_csv(f"{repo}/output/standard_metrics.csv"), t["sites"])))
    res["_groups_vec"] = [int(g) for g in t["groups"]]; res["_sites"] = t["sites"]; res["_parts"] = {m_: [int(v) for v in t["parts"][m_]["labels"]] for m_ in INDICES}
    return res, pr

if __name__ == "__main__":
    wav_dir, repo, out = sys.argv[1], sys.argv[2], sys.argv[3]
    res, pr = analyse(wav_dir, repo); pr.to_csv(out + "_per_ring.csv", index=False); json.dump(res, open(out + ".json", "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if not k.startswith("_") and k not in ("sonified_dates", "phenology_departure")}, indent=1))
