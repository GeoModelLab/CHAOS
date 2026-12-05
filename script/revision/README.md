# Analyses added in the revision (iScience ISCIENCE-D-26-10538)

Python 3 (numpy, scipy, pandas, scikit-learn), R with phenofit, and Node.js with Playwright for the renders of the web application.
Run from the repository root unless stated otherwise.

| Step | Command | Output (`output/revision`) |
|---|---|---|
| Indices, fidelity, typology on a folder of WAV files | `python script/revision/run_analysis.py <wav_dir> . output/revision/<name>` | `<name>.json`, `<name>_per_ring.csv` |
| Sonified transition dates with the phenofit protocol of the article | `Rscript script/revision/sonified_dates_phenofit.R <name> output/revision/<name>_per_ring.csv` | `departures_<name>.csv`, `sonified_dates_<name>.csv` |
| Stability (leave one slice / one site out) | `python script/revision/stability.py output/per_second_metrics.csv` | `stability.txt` |
| Benchmark on the source variables | `python script/revision/benchmark_raw_variables.py` | `benchmark.txt` |
| Audio of the web application, reference settings | `node script/revision/render_browser_audio.js` | WAV files in `wav_paper/` |
| Sensitivity analysis (19 variants, 4 ablations) | in `script/revision/sensitivity/`: `node render_variants.js`, then `python analyse.py`, `python aggregate.py`, `python slices.py` | `Table_S5_sensitivity_all_variants.csv`, `sensitivity_variants_per_ring_and_results.zip` |
| Map of the sites (Figure S1) | `python script/revision/site_map.py` | figure |

The three renders compared in Table 4:
`reference_render` = `data/wav` (render of 10 July 2026, analysed in the article);
`earlier_render` = `data/wav_earlier_render` (same patch, channel gains 0.30 / 0.15 / 0.29, NEE filter resonance 0.65);
`browser_reimplementation` = `docs/index.html` with the controls in their initial position.

The encodings of the sensitivity analysis are defined in `sensitivity/variants.json` and rendered by the engine of
`docs/index.html`. The published page was checked against the version used for the analyses: the 24 encodings
(reference, 19 variants, 4 ablations) are identical sample by sample at the 15 sites.

`phenofit_port/` documents the port of the phenofit steps used by the web application for the sonified transition
dates, with its comparison against the R package (1,620 dates).
