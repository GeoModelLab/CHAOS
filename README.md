# CHAOS: Composite HArmonics from Organic Signals

Data, code and web application for the article

> Bregaglio S., Ricotta C., Bajocco S. *Sonifying canopy greenness and carbon exchange integrates complementary views of forest functioning.* iScience (in revision).

CHAOS turns the mean year of gross primary production (GPP), ecosystem respiration (RECO), net ecosystem exchange (NEE)
and canopy greenness (EVI) of a forest into one minute of sound, and analyses that sound with ecoacoustic indices.

**Archive:** [https://doi.org/10.5281/zenodo.24886965](https://doi.org/10.5281/zenodo.24886965) (repository and demonstration video, Video S1).

**Web application:** <https://geomodellab.github.io/CHAOS/> (source: `docs/index.html`, a single file that also runs offline).
With the controls in their initial position it reproduces the encoding of the article; the analysis panel recomputes
indices, sonified phenology, ordination and clustering for the 15 sites or for records loaded by the user
(`docs/chaos_example_FR-Fon.csv` shows the input format).

## Contents

| Folder | Content |
|---|---|
| `data/fluxes/` | Climatological hourly records of the 15 sites (FLUXNET2015, AmeriFlux, JapanFlux) |
| `data/wav/` | The 15 audio files analysed in the article (render of 10 July 2026) |
| `data/wav_earlier_render/` | Earlier render of the same patch (15 June 2026), used in the robustness analysis |
| `script/sonifier.vl` | The sonification patch (vvvv gamma, VL.Audio) |
| `script/*.R` | Analyses and figures of the article (`Flux_analysis.R`, `Sonification_analysis.R`, `Site_characterisation.R`, `Cluster_validation.R`, `Figure_1.R` … `Figure_7.R`) |
| `script/revision/` | Robustness, sensitivity and benchmark analyses added in the revision (see its README) |
| `output/` | Tables produced by the scripts; `output/revision/` holds the results of the revision analyses |
| `docs/` | The web application |
| `checks/` | Reproducibility checks run on the machine of the original submission |

## Software

R 4.4.2 with phenofit 0.3.10, soundecology 1.3.3, seewave 2.2.4 and tuneR 1.4.7; Python 3 with numpy, scipy, pandas and
scikit-learn (`script/revision/requirements.txt`); Node.js with Playwright for the scripted renders of the web application.

## Reproducing the results

1. `script/Flux_analysis.R`: climatological records and classical transition dates.
2. `script/Sonification_analysis.R`: acoustic indices, fidelity and sonified phenology from `data/wav/`.
3. `script/Site_characterisation.R` and `script/Cluster_validation.R`: typology of the sites and its validation.
4. `script/Figure_*.R`: figures.
5. `script/revision/README.md`: analyses of the revision (alternative renders, sensitivity to the encoding, stability, benchmark, validation of the web application).

## Contact

Simone Bregaglio, CREA – Research Centre for Agriculture and Environment (simoneugomaria.bregaglio@crea.gov.it)
