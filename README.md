# Individual variation and uncertainty in elephant movement and habitat selection — Mana Pools, Zimbabwe

Analysis code and non-sensitive results for the manuscript

> Mukomberanwa, N. T., & Zvavashe, P. *Quantifying Uncertainty and Individual-Level Variation in African Savannah
> Elephant Movement and Habitat Selection in the Mana Pools Landscape, Zimbabwe: A Multi-Model Bayesian Framework*
> (in review).

The workflow analyses GPS tracks of ten African savannah elephants (*Loxodonta africana*; 64,976 screened 3-h fixes,
August 2020 – January 2026). It covers home ranges, state-space regularisation and hidden Markov behavioural states,
environmental covariates, resource- and step-selection functions, and Bayesian models (brms/Stan and INLA). The
scripts adapt the course material *Advanced Animal Movement Modelling* to the Mana Pools data.

## Data availability

**The GPS data are not included in this repository.** Elephant locations are sensitive to poaching. The tracks, and
every product derived from them at the level of individual fixes, are withheld:

- processed tracks and covariate tables;
- rasters and model objects;
- maps of elephant locations;
- raw console logs, which print rows of the data.

The data are available from the corresponding author on reasonable request, with approval of the Zimbabwe Parks and
Wildlife Management Authority (ZPWMA). The environmental layers (MODIS MOD13Q1 NDVI, ESA WorldCover 2021, GHS-POP
2020, OpenStreetMap water, AWS terrain tiles) are public, and the scripts download them.

To run the code, place a CSV at `raw_data/all_elephants_combined.csv` with the columns `elephant_id, timestamp,
latitude, longitude` (WGS84; timestamps in local time, e.g. `8/26/2020 0:00`). Also provide a study-area polygon at
`raw_data/createdmana.shp`.

## Repository layout

```
R_mana10/
  00_Prepare Mana elephant data.R   select collars (4557 excluded), add ERA5-Land temperature
  utils.R, palette_fix.R            helper functions; colour palettes for 10 animals
  Session_1/  data cleaning and exploration (duplicate removal; stopped collar 3905 removed)
  Session_2/  KDE, dBBMM, seasonal AKDE (ctmm), comparison of space-use estimators
  Session_3/  burst definition, aniMotum state-space regularisation (3 h), move persistence,
              hidden Markov models (momentuHMM; 2-4 states, multiple imputation, temperature covariates)
  Session_4/  download and processing of environmental covariates
  Session_5/  RSF availability and covariate extraction; RSFs (GLM, GAM, glmmTMB); SSF, mixed SSF, iSSF,
              path simulation and utilisation distributions (amt)
  Session_6/  Bayesian step-length model (brms; INLA check), multinomial models of behavioural state,
              seasonal home-range regression, Bayesian RSFs with random slopes and a Gaussian random field (inlabru)
  Revision1/  analyses added in revision (see below), Figure S1, and R1_figures.R (publication figures)
  extra_03_state_maps.R             redraws HMM state maps from the exported state file
_runner/
  run_one.R   runs one script in a fresh R session, saves figures/console log, caps cores
  run_all.R   runs sessions in order with an optional cool-down between scripts
results/
  run_summary.csv                   errors / figures / data outputs for every script
  tables/akde_seasonal_areas.csv    95% AKDE area, CI, effective sample size and model for 83 elephant-seasons
  revision1_extra_analyses/         outputs of R_mana10/Revision1/R1_extra_analyses.R
  figures/                          model diagnostics, coefficient and marginal-effect plots (no maps);
                                    manuscript_revision1/ holds the revised manuscript figures that show no locations
```

## Script-to-manuscript map

| Manuscript section | Script(s) |
|---|---|
| 2.2 Data screening, Figure 4 | `Session_1/01_Clean and explore tracks.R` |
| 2.3 Environmental covariates | `Session_4/01_…`, `Session_4/02_…` |
| 2.5.1–2.5.2 RSFs and RSS (Figures 8, 9) | `Session_5/01_…`, `Session_5/02_Fit RSFs.R` |
| 2.5.3 SSF / iSSF, simulated UDs (Figures 10–13) | `Session_3/01_…` (regularisation), `Session_5/03_Fit SSFs.R` |
| 2.5.4 Bayesian RSFs (Figures 14–16) | `Session_6/05_Fit Bayesian RSFs.R` |
| 2.6 Bayesian step-length model (Figures 17–20) | `Session_6/01_…brms.R`, `Session_6/02_…inlabru.R` |
| 2.7 Behavioural states (Figures 21–24) | `Session_3/05_Est HMM states_MultImp_covar.R`, `Session_6/03_…` |
| 2.8 Seasonal home ranges (Figures 25, 26) | `Session_2/03_AKDE.R`, `Session_6/04_…` |
| Revision analyses, Table S3, Figure S1 | `Revision1/R1_extra_analyses.R`, `Revision1/figS1_used_vs_available.R` |
| Revised Figures 8, 9, 14–23, 25, 26; Appendices 1, 3–6 | `Revision1/R1_figures.R` |

## Analyses added in revision (`R_mana10/Revision1/R1_extra_analyses.R`)

1. **Availability sensitivity.** The RSFs were refitted with individual availability: 10 points per fix within each
   elephant's 95% MCP (third-order selection). Selection for areas near water remained but weakened (mixed RSF: RSS per
   SD 0.21, 95% CI 0.06–0.68), and its between-individual SD halved (3.68 → 1.93). Avoidance of settlements
   disappeared (0.71, 0.48–1.06), and the GAM no longer diverged.
2. **Observed vs simulated utilisation distributions.** Bhattacharyya's affinity was 0.37 for the simulated UD
   against all observed locations, and 0.20 against the first 200 steps per elephant. The corresponding values for a
   uniform null were 0.12 and 0.04.
3. **Step-length model on regular steps.** The model was refitted to the 58,547 steps lasting 3 h ± 15 min. The
   estimates were essentially unchanged; for distance to water, γ = −0.24 (95% CrI −0.25 to −0.23).

## Running the workflow

Requirements: R 4.6.0. The required packages are listed at the top of each script, with an installer block in
`Session_1/01_Clean and explore tracks.R`. momentuHMM ≥ 2.0 (GitHub) is needed for TMB fitting. INLA comes from
https://www.r-inla.org.

From the project root (bash):

```bash
RUNNER_SCRIPTS_DIR=R RUNNER_SUFFIX=_mana10 RUNNER_MAX_CORES=3 RUNNER_COOLDOWN_SEC=300 \
  Rscript runner/run_all.R Session_1 Session_2 Session_3 Session_4 Session_5 Session_6
Rscript R/Revision1/R1_extra_analyses.R
Rscript R/Revision1/R1_figures.R
```

The scripts read and write `processed_data_mana10/`, `rasters_mana10/` and `results_mana10/Session_*`. These folders
are listed in `.gitignore` and must never be committed, because they contain location data. Run `R_mana10/00_Prepare
Mana elephant data.R` first to create `raw_data/ten_herds_no4557.csv`. The full run takes about 1.5 days on a
4-core laptop, most of it the iSSF path simulation (about 12 h).

## Licence and citation

[Add a licence (e.g. MIT for code) and the citation/DOI of the published article before making the repository public.]

Contact: Nobert Tafadzwa Mukomberanwa (nobertmukomberanwa@gmail.com); Panashe Zvavashe.
