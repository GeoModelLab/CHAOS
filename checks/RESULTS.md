# Reproducibility checks, 28 Nov 2026 (machine of the submission)

Run: `source("checks/check_env.R")` in R 4.4.2 (Windows 11), phenofit 0.3.10, soundecology 1.3.3, seewave 2.2.4, tuneR 1.4.7.

- Classical transition dates: the rerun of the Flux_analysis.R settings reproduces `output/standard_metrics.csv`
  exactly (240 of 240 dates). On Linux (R 4.3.3, phenofit 0.3.11) 178 are identical and 227 within one day:
  the residual is numerical and platform-dependent.
- ACI: the stored per-second values equal `acoustic_complexity(max_freq = 1200, j = 0.2)` (max difference 5e-9),
  not `max_freq = 3000` as written in Sonification_analysis.R. The script must be set to 1200 Hz.
- Number of clusters, classical partition (EVI + GPP + RECO dates, k = 3) and four groups (Ward.D2, k = 4):
  as in `script/old/Q3_site_characterisation.R`, which produces `output/mca_vs_classical_ari.csv` and must be
  added to the public scripts.
- Phenological departures in the text of the submitted manuscript correspond to the June render of the audio
  (higher channel gains); Figure 3C and `phenology_departure_signtest.csv` correspond to the final render (10 July).

# Checks on the published web application, 5 Dec 2026

- `docs/index.html` (frozen on 30 Nov 2026), controls in their initial position: the audio of the 15 sites is identical,
  sample by sample, to the WAV files analysed for the "browser re-implementation" column of Table 4
  (`node script/revision/render_browser_audio.js`).
- The 24 encodings of the sensitivity analysis (`script/revision/sensitivity/variants.json`: reference, 19 variants,
  4 ablations) rendered by the published page are identical, sample by sample at 16 bit and at the 15 sites, to those
  rendered by the version of the page used for the analyses.
- In the page, with the reference settings, the two-cluster partition of each of the six indices and the four groups of
  sites coincide with those computed by `script/revision` on the same audio (ARI = 1.00); the sonified transition dates
  come from a port of the phenofit steps (see `script/revision/phenofit_port`).
