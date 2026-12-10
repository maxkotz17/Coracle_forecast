# Coracle_forecast

Attributable coral heat stress (DHW) and bleaching forecasts for the 2026/27 El Niño. Extends the
Coracle attribution framework (Kotz et al. 2026, bioRxiv 10.64898/2026.09.08.750055; code in
`../Coracle/` locally and `~/Coracle/` on the HPC) from observed CoralTemp SSTs to bias-corrected
SEAS5 seasonal forecasts produced by a UCT colleague.

## Method in one paragraph
Daily forecast SST → hotspot (SST − CRW MMM) → DHW (hotspots >1 °C summed over 84 days / 7, monthly
max; the 84 days before initialization are observed CoralTemp). Counterfactual: hotspot −
slope(site, day-of-year) × ΔGMT, where slopes are Coracle's regressions of CoralTemp hotspots on
9-yr-smoothed ERA5 GMT (1985–2024) and ΔGMT is the smoothed GMT level at the end of the record
(2025) minus the 1940–69 mean (= 1.169 °C; removes *current*, not future, warming, so
conservative). Bleaching: linear FE impact model (Percent_Bleached ~ DHW + DHW:|lat| | Site + Year +
Ecoregion×Month, Conley 200 km); fixed effects cancel in attributable changes.

## Study design: hindcast vs forecast split (user decision)
- The 2026/27 El Niño starts in **May 2026**. Hindcast validation uses only target months up to **2026-04**
  (`coracle_utils.HINDCAST_END`, `hindcast_only()`; applied in 23 and defensively in 24/47); the
  bleaching validation surveys end in 2024. The paper forecasts the current El Niño's impacts from initializations
  2026-05 onwards (May-October 2026 runs of 05 → 19 → 09, tags `<init>_dGMT2025_coraltemp`).
- Figures: `figs/hindcast_validation/` (skill, verification, bleaching validation, exploratory skill scripts) and
  `figs/Nino_forecast/` (time series, maps, FAFR/exceedance curves, impact curves, East Africa diagnostics);
  `figstyle.py` creates both. bleaching_additions/exploratory/<source>/ keep their own `figs/`.

## Where things run
- **Local** (`~/Documents/projects/Coracle_forecast`, source of truth for code): impact models (109, 105), bleaching validation
  (41, 47, 75, 80, 87, 106), all figures and tables, the drivers (`submission_scripts/run_*.sh`, which submit the HPC steps over ssh).
- **HPC** (`ssh nord4`, `~/Coracle_forecast`): everything touching forecast data (01, 02, 04, 05, 09/09b, 16-20, 22, 26, 48-50, 57,
  61, 71, 76, 79, 88, 90, 98, 99, 103); outputs in `/esarchive/Coracle/forecast_attr/`, copied to data/ by the drivers. Python env: `module load CONDA-FORGE/miniforge3-23.3.1-1; eval "$(conda shell.bash hook)";
  conda activate climate` (non-interactive ssh otherwise gives Python 2.7).
- Sync: local `main` tracks remote `hpc` (`nord4:Coracle_forecast`, `updateInstead`), so
  `git push hpc main` updates the HPC working tree. Never edit code on the HPC. Pull small outputs
  back with `scp`. After a rerun copy back the outputs of EVERY initialisation, not only the latest (2026-12-03: the local May-Oct
  pixel_metrics were still from 2026-11-06 until re-fetched; only latest-init scripts read them). Model files the HPC needs
  (model_outputs/v2_mixed params / vcov / fixed effects / k, data/ panel, regions, reef areas) were checked identical on 2026-12-03.
- GitHub: `origin` = `git@github.com:maxkotz17/Coracle_forecast.git` (local `main` tracks `origin/main`);
  push to both remotes (`git push origin main && git push hpc main`). Data, figures and `forecast-readme.docx` are not in git (figs/ and data/ untracked, some paths gitignored), EXCEPT the press-team data
  `press/` (top level since 2026-12-08, user; was figs/Nino_forecast/v2_mixed/press/): self-contained `100_plot_press_figure.py`, README.md, `<init>/data/` and `<init>/figures/` (PNGs allowed by .gitignore);
  run_new_init.sh writes but does not commit them).
- SLURM: `sbatch -A bsc32 -q bsc_es ...` from a clean shell (conda not activated). Request modest
  resources (≤8 CPUs, ≤2 h); big requests sit in the queue for days. Wrappers in `submission_scripts/`. Memory is
  1.88 GB per CPU, so CPUs are often requested for memory: 05 pixels needs ~13 GB (8 CPUs) but only ~3 min per part
  (request 20 min); keep time limits tight so jobs backfill.

## Code layout and drivers (user 2026-12-02; README.md = the map for collaborators)
- Collaborators (user 2026-12-02): Puja shares the press data with the press team's graphic designer and gets the GitHub repository.
- Top level = the current workflow only. Superseded scripts were moved with `git mv` to `legacy/` (README there): the survey-site forecast
  chain (03, 06, 08, 11, 13, 14), the first and own impact models and their diagnostics (07, 10, 27, 31, 34, 36, 37, 42, 53, 55, 64, 65,
  66, 67, 68, panel_additions.R), `bleaching_additions/` (incl. its gitignored data: 74 and 26's old modes read
  `legacy/bleaching_additions/data/additions_surveys.csv`), PLAN_*.md, and the drivers run_forecast_sites / run_03_bootstrap /
  run_provinces_rerun / run_v2_validation_forecast / run_skill_chain. Their rows in the table below are history.
- Drivers (local, `submission_scripts/`, shared helpers in `driver_utils.sh`: step / run / run_or_stop / sub / py / wait_ok / fetch / push_hpc):
  `run_new_init.sh <init> [--local]` (HPC 04 -> 05 / 22 -> 19 / 20 / 88 / 99, 57 -> 98; local 83, 92, 93 ts, 89 both rules, 91 bleaching k / p50,
  97 Figure 2 and its 10% version, 108, 100_press_data + 100_plot), `run_additional_diagnostics.sh <init> [--local]` (61 -> 62, 09, 12, 21, 35, 52, 85,
  91 other variants, 93 ts, 95, 97 variants: other views of the same forecasts, kept for a possible SI), `run_validation.sh` (was
  run_skill_figures.sh: 47 / 41 [t30] = forecast k, pushed to the HPC; leave-out 47 / 41 l5yo, 75, 80, 87; past-only 106; figures 78, 94, 108), `run_impact_model.sh` (after a Coracle update: 109 -> HPC 26 coracle / 71 / 103 main, l5yo, every
  expanding fit -> 105 -> run_validation.sh -> HPC 19 / 20 every init, 90 2015 / 2023, 99 -> 86, 74, run_new_init --local,
  diagnostics --local). Tested 2026-12-02/03: run_new_init --local, run_additional_diagnostics --local and run_validation run end to end
  and reproduce the existing outputs exactly; the HPC submission steps are unchanged commands but were not resubmitted, and
  run_impact_model.sh has not yet run as a whole. HPC-side drivers unchanged: run_l5yo.sh, run_expanding_window.sh, run_forecast_pixels.sh, run_py_part.sh, run_17/18/48/49/09.

## Products and validation since 2026-12-06 (user; supersedes earlier statements below where they differ)
- **Forecast cells** = reef locations of the five forecast provinces with Allen Coral Atlas Coral/Algae area > 0 (`coracle_utils.forecast_cells`): 44,022 of the 58,587 reef-extent
  locations (half of the Caribbean ones drop out); every forecast product, map, DHW validation and the DHW k. The bleaching validation keeps all surveys (6% lie on cells without mapped
  Coral/Algae; corals were observed there). 56,620 of all 74,338 locations have Coral/Algae (55,529 is the number among Coracle's 72,472 gap-free cells).
- **Weights**: extent of exposure / bleaching in % of reef area (incl. Figure 1a); skill scores and k tuning count every cell or survey equally (79 reports the area-weighted bias as a check).
- **Severe bleaching (>= 30%) without the NW Pacific** (`SEVERE_PROVINCES`, `provinces_for(var, thr)`): its model levels off at ~25%, although 9% of its surveys show >= 30%, so this is a limit of the
  model, not of the region. Bleaching >= 10% and DHW keep all five provinces.
- **Percentages quoted** = % of the reef area of ALL FIVE forecast provinces, at every threshold ("Global"; NW Pacific counted as not severely bleached, 4.7% of the area).
- **One tuned rule `k`** per threshold (10%: 41, 30%: 41 t30, DHW: 79); the "10% k for every threshold" and the nested `kn` are gone. Checked: with separate k no forecast area is called at 30% but
  not at 10% (all 2026 inits and leads, fact and cf; only the observed-without-warming series of the Caribbean has a small inversion, <= 2% of area); hindcast surveys <= 1% outside the NW Pacific (there up to 23%). Press files keep the suffix `kn` for this rule.
- **Two hindcast tests scored identically** (`skilltests.py`): past-only (2016-2024) and leave-out (all years); DHW 76_dhw_skill, bleaching 106 / 75. References like for like (user 2026-12-07): 50% rule vs climatology with the 50% rule, tuned k vs
  climatology with its own tuned k; SEDI of a climatology / forecast that never predicts an event is undefined and set to 0 (no skill; the 50% climatology of bleaching >= 30% and of every past-only bleaching case), then
  tested like all others. Every score is tested (user 2026-12-07, second round): anomaly correlation, ROC, SEDI, hit rate one-sided higher, false alarm rate / ratio one-sided lower than the same-rule climatology (false alarm ratio where nothing is ever predicted = 1 - event frequency, no skill); frequency bias two-sided different from 1 (predicted and observed event counts swapped by year; filled marker = BIASED; >= 6 years). With the 50% rule a climatology that never predicts has hit rate 0 and false alarm rate 0, so the hit-rate test is nearly automatic and the false-alarm-rate test cannot be passed. Tests keep whole years / seasons together over all provinces: ROC and SEDI = year swaps (20,000, or all 512 for the 9 past-only years), anomaly correlation and temporal skill = seasons / years
  permuted jointly. Province-year swaps rejected (user 2026-12-06): no more power (effective event years 4.0 -> 5.2 at 30%), gains not independent within years. One testability rule for every score: strata with < 5
  years / seasons (past-only El Nino: 3 for bleaching, 4 for DHW; at most 2^n swaps, so p >= 0.06) get no markers. Past-only bleaching (and the leave-out test on 2016-2024): tests only for all surveys together, none by El Nino / non-El Nino (user 2026-12-07).
- Results, tuned-k SEDI leads 1-7 (* p < 0.05): DHW >= 4 past-only 0.97-0.77, leave-out 0.97-0.72 (all *). Bleaching >= 10%: past-only 0.67* 0.58* 0.45 0.52 0.47 0.52 0.49 (climatology 0.38), leave-out 0.68* 0.62* 0.51
  0.48 0.51* 0.50* 0.50* (0.34). Bleaching >= 30%: past-only 0.80* 0.52 0.42 0.51 0.42 0.48 0.52 (0.21; ~4 effective years), leave-out 0.70* 0.57* 0.53* 0.60 (p 0.052) 0.53* 0.49* 0.53* (0.19). Anomaly correlation of bleaching:
  leave-out significant at every lead, past-only to lead 4.
- Figures: Figure 1 in two versions to choose from with the co-authors, `figs/hindcast_validation/v2_mixed/skill/skill_overview_{pastonly,leaveout}.png` (108); SI `skill_scores_*.png` (78) and `temporal_skill.png` (94) in
  the same folder; Figure 2 = `nino_forecast_bleaching_k_high_paper`, its >= 10% version for the SI / ED = `nino_forecast_bleaching_k_paper` (97); Figure 3 = 92; Figure 4 = 93 `ts`. The spatial (within-season / month) skill is no
  longer computed (legacy/75, legacy/76). Latest initialisation stays November 2026 (user 2026-12-06).
- Paper figures since 2026-12-08 (user): Figure 2 (and its >= 10% version) shows only the latest initialisation (tuned k solid, 50% rule dashed) and 2026 observed up to the month before it, one observed line per
  event with the tuned k (2026 also with the 50% rule, black dashed; user 2026-12-10); Figure 3 = four maps stacked vertically (a peak DHW, b P(DHW >= 4), c peak bleaching, d P(bleaching >= 30%)); Figure 4 = a-c time series, d FAFR map, e FAFR curves (exceedance curves
  dropped; still in 93 without `ts`). Labels: "Share of reef area at risk of severe bleaching (%)", "tuned risk" = tuned k, "50% risk" = 50% rule. Previous versions: `archive/paper_figs_2026-12-07/`.
- Previous outputs: `archive/pre_coralmask_2026-12-06/`, HPC `forecast_attr/archive_pre_coralmask_2026-12-06/`. Scripts moved to legacy/: 23, 24, 59, former 75, 76, 78, 94, 96, 98, 104, 106, 108.

## Pipeline (per initialization, e.g. `2026-10`)
| Script | Where | What |
|---|---|---|
| 01_site_pixel_map.py | HPC | Coracle sites → nearest forecast `coord_id`, CRW MMM, region → `data/sites_map.csv` |
| 02_GMT_delta.py (+09b_append_ERA5_GMT.py) | HPC | ΔGMT for end years 2024/2025 → `data/dGMT.csv` |
| 03_bootstrap_slopes.py | HPC | 100 block-bootstrap (W=2) slope samples (Coracle 07 recipe) |
| 04_preinit_obs.py | HPC | Observed hotspots before init; per-day site files, extracted once (`04_preinit_obs.py all`) |
| 05_forecast_cf_DHW.py | HPC | Factual + counterfactual monthly DHW → `DHW_sites_<tag>.nc` |
| 06_attribution_metrics.py | HPC | Per-site and regional exposure/attribution metrics |
| 07_regional_impact_models.R | local | Global + regional impact models, CV → `model_outputs/` |
| 08_forecast_bleaching.py | HPC | Factual/counterfactual/attributable bleaching (global + regional models) |
| 09_plot_timeseries.py `<tag> pixels <spec> [rule=k\|p50]` | HPC or local | Regional time series of % locations exceeding DHW 4/8 and bleaching 10/30%, forecast vs counterfactual, one figure per product (`_p50` conservative 50% rule, `_k` tuned k for DHW and bleaching; no shading since 2026-11-04: the LOYO k range was small next to the realisation spread and misleading); coral reef provinces, labels as Figure 1, bleaching panels only for regions with a model → `figs/Nino_forecast/<spec>/timeseries_pixels_<tag>_{p50,k}.png` (GIFs: 52) |
| 10_plot_impact_curves.py | local | Regional vs global impact curves (Coracle Fig 1b style) |
| 11_map_data.py → 12_plot_maps.py | HPC → local | Forecast and attribution maps |
| 13_forecast_stats.py → 14_plot_FAFR_curves.py | HPC → local | Summary table, FAFR curves |
| 15_meow_regions.py | local | MEOW ecoregion → region (majority of sites) for all forecast locations |
| 16_pixel_map.py | HPC | Location table for all 74,338 forecast locations → `data/pixel_map.csv` |
| 17_extract_hotspot_pixels.py | HPC | Daily CoralTemp hotspots 1985–2024 at all locations, one file per year |
| 18_bootstrap_slopes_pixels.py | HPC | Central + bootstrap slopes per parquet part (shared seed across parts) |
| 19_pixels_aggregate.py `<tag> [l0 l1] [spec]` | HPC | Combine 8 parts: per-location metrics, regional time series, stats, FAFR curves; `v2_mixed` / `v2_linear`: bleaching via impact.py (models of 53, needs `model_outputs/<spec>/params.csv`, `vcov_*.csv` and `data/impact_regions.csv` copied to the HPC), outputs `*_<spec>.csv` (submit with `run_py_part.sh 19_pixels_aggregate.py <tag> v2_mixed`, 8 CPUs, ~10 min). Spec runs: forecast coral reef provinces only (`coracle_utils.FORECAST_PROVINCES`, user 2026-11-03), bleaching thresholds 10% / 30% both as % of all these locations (nested), exposure (k product) = at any lead month of the window the fraction of members / realisations >= threshold reaches k(region, lead) tuned on all years (bleaching: 41 `bleaching_agreement_k_regional_allyears.csv` tuned at 10%, also used for 30% (user 2026-11-03); DHW: 79 `dhw_k_regional_allyears.csv`; both copied to the HPC); 50% rule kept as `exposed_*_50` (used by the maps 12) |
| 20_exceedance_curves.py `<tag> [l0 l1] [spec]` → 21_plot_exceedance_FAFR.py / 35 `<tag_leads> [spec]` | HPC → local | Global figure (21; per-region figures dropped 2026-11-02, regions in 35): exceedance curves (Coracle ED Fig 6 style) + FAFR curves; `v2_mixed`: bleaching via impact.py (draws as 19, levels to 100%), `*_<spec>.csv` → `figs/Nino_forecast/<spec>/` |
| 22_obs_dhw_pixels.py | HPC | Verification: observed monthly DHW, persistence baseline, climatology per part |
| skilltests.py | — | Shared scores and significance tests of both hindcast tests (2026-12-06): ROC / SEDI / H / F / FAR / bias of the 50% rule and tuned k, year-swap tests, k tuning, bleaching anomaly correlation |
| 76_dhw_skill.py `leaveout\|pastonly` | HPC | DHW >= 4 skill of both tests on the forecast cells (57 counts, 22): all scores, anomaly correlation of the % of cells (ensemble mean), by initialisation month and leave-out on 2016-2024 (leaveout run), within-cell temporal skill → `skill/dhw4/` (copy to data/skill/dhw4/); 8 CPUs, 15 min / 2 min |
| 26_survey_forecast_dhw.py [panel\|allpop\|v2] → 27_bleaching_r2.R | HPC → local | Forecast DHW at the validation surveys (v2: input of 41/47); 27: within R² and DHW coefficient of the impact model with observed vs forecast DHW by lead (read by 34) |
| 31_bleaching_roc_pooled.py | local | Bleaching ROC areas of the coracle_v1 / regional (07) models, pooled and per region (read by 34, 36); `loyo <spec>`: leave-one-year-out scores |
| 34_plot_regional_impact_SI.py | local | SI figure on regional impact models: a-f impact curves (10), g-h R² and DHW coefficient by lead (27), i per-region bleaching ROC with regional models (31 regional). Shared panels in `skillplots.py` |
| 35_plot_exceedance_FAFR_regions.py | local | SI: exceedance curves and FAFR curves for all 9 non-global regions (incl. Red Sea, Eastern Indo-Pacific, "Other reefs"), DHW \| bleaching pairs, 2 regions per row; panel functions from 21 (global version = main text) |
| 37_loyo_impact_model.R → 31_bleaching_roc_pooled.py loyo | local | Leave-one-year-out refits of the global impact model per survey year → `global_linear_lat_coefs_loyo.csv`; 31 `loyo` scores each survey with the fit without its year (`*_loyo.csv`) plus binary hit rate / FAR / bias in-sample vs LOYO (`bleaching_binary_loyo.csv`) |
| 41_tune_bleaching_agreement.py `<spec> [t<N>]` | local | Yes/no bleaching rule = >= k of 1000 realisations (member x parameter draw, as 19) predict >= threshold; k tuned per coral reef province and lead to frequency bias 1, leave-one-year-out (`bleaching_agreement_k_regional.csv`, used by 75) and on all years (`_allyears`, the forecast product of 19); also its own scores and `bleaching_agreement_tuning.png` |
| 42_bleaching_survey_table.py | local | LaTeX → PDF/JPG table of validation surveys (and ≥ 10% bleached) per region: all, non-El Niño, each El Niño window (from 36's tables) → `tables/bleaching_survey_table.{tex,pdf,jpg}` |
| 47_probabilistic_skill.py `<spec> [t<N>]` | local | Per-survey realisations of the hindcast validation: p = fraction of the 1000 realisations >= threshold and s = mean predicted bleaching, leads 0 (observed DHW) - 7 → `model_outputs/<spec>/survey_prob.parquet` (input of 75). Exploratory probabilistic scores / DHW part / figures dropped 2026-11-02 (git history) |
| bleaching_additions/01-09 (`run_pipeline.sh`) | local (06 HPC) | ALL bleaching observations added to the Coracle panel, one folder and pipeline (user 2026-11-09; merged gbr_external, hawaii_external, nwpacific_external, Atlantic_external, noaa_crw_external, mermaid_topup, outputs reproduced byte for byte): 01 downloads, 02 harmonise per source (GBR AIMS/JCU/GBRMPA/GCBE3, Hawaii HCBC, NW Pacific Moni1000 + GCBE3, Atlantic NOAA CRW + FRRP), 03/04 GBR overlap + selection, 04 MERMAID Fiji (API cached), 05 NOAA CRW other provinces (after the others: literal copies), 06 observed DHW for all sources on the HPC (one job, `all gbr_all`, 4 CPUs ~5 min), 07 additions (sites = 0.5 km x programme x depth band, one per site-month, >= 2 site-months, post-peak rule), 08 → `bleaching_additions/data/additions_surveys.csv` (one row per candidate site-month, `addition`, `dataset`, `keep`, DHW; copy to the HPC for 26 v2), 09 checksums. README with run order and old → new script names. Exploratory analyses (GBR aerial / latitude / thermal / binned / sigmoid, per-source slope comparisons) and per-source READMEs in `exploratory/<source>/`. Data gitignored (HPC copies of the old folders: `archive/additions_folders_2026-11-09/`) |
| 52_timeseries_gif.py `[spec]` | local | Animated GIF of Fig. 2 (09 `timeseries_pixels_<init>_dGMT2025_coraltemp.png`) across inits 2026-05 onwards, init month above each frame → `figs/Nino_forecast/[<spec>/]timeseries_pixels_inits.gif` (09/12 take `[spec]` after `pixels` → `figs/Nino_forecast/<spec>/`); with a spec one GIF per forecast product (`_k`, `_p50`) |
| 53_impact_models_v2.R | local | New baseline impact models (PLAN_aerial_baseline.md): `v2_mixed` (main; forms user 2026-10-30 after 67/68 with all additions: sigmoid (fixest feNmlm, 0 <= A <= 100, profile-grid starts of sigmoid_fit.R) where Delta BIC favours it = GBR, NW Pacific, Western Indian Ocean, Coral Triangle (one province since 2026-11-06; Delta BIC -39, A and x0 poorly identified: only 24 surveys at DHW >= 8); linear = Tropical Atlantic (Caribbean), Central Pacific, Red Sea & Arabia; global sigmoid kept as reference only; regions = groups of MEOW provinces of 63; Tropical Eastern Pacific: no bleaching model; sample incl. panel_additions.R; SE Conley 200 km, year clusters where not positive definite) and `v2_linear` (linear everywhere); targeted survey exclusions of 65 removed; full + LOYO fits, covariances, fixed effects → `model_outputs/<spec>/` |
| impact.py | — | Heat-driven bleaching f(DHW) − f(0) for `coracle_v1` / `v2_mixed` / `v2_linear`, region → model (impact_regions.csv of 63; No_model → "None": NaN bleaching), LOYO parameters, covariance draws. 31 (`loyo <spec>`), 41/44/47 (`<spec>`) take a spec argument (v2 survey sample of `26 v2`; outputs in `model_outputs/<spec>/`, `figs/hindcast_validation/<spec>/`); without it they reproduce the coracle_v1 outputs exactly |
| 57_dhw_cell_counts.py `<year>` | HPC | Cell-level member counts (DHW >= 4 and >= 8, members 0-24) per init/lead/cell → `skill/cell_counts/` (input of 76, 79; 2 CPUs, ~1 min per year) |
| 79_tune_dhw_k.py | HPC | DHW k of the k forecast product (user 2026-11-02, as 41 for bleaching): member fraction threshold (steps of 1/25) per forecast region, threshold (4, 8) and lead with frequency bias closest to 1, all hindcast years → `model_outputs/dhw_k_regional_allyears.csv` (read by 19; copy locally) and leave-one-year-out → `dhw_k_regional.csv` (shading range); k 0.20-0.56, lowest for the GBR |
| 61_monthly_map_data.py `<tag> ...` → 62_plot_monthly_maps.py `<tag>|gif [spec]` | HPC → local | Monthly forecast maps: ensemble-median monthly DHW per location and lead (61, `data/monthly_maps/`); 6 x 2 maps (lead months 2-7: DHW | heat-driven bleaching, impact model via impact.py, default coracle_v1 → `figs/Nino_forecast/monthly_maps/`; `v2_mixed` → `figs/Nino_forecast/v2_mixed/`) per init and a GIF over inits |
| 63_impact_regions.py | local | One coral reef province definition for fitting (53) and applying (impact.py) the impact models: groups of whole MEOW provinces within realms (user 2026-10-30; own model if >= 40 surveys at DHW >= 4 in >= 3 years, otherwise joined to a neighbouring group of the same realm): Caribbean (Tropical Atlantic), GBR, Coral Triangle (+ Sahul / NW + W Central Australian Shelf; one province since 2026-11-06, `ct_part` only for 67's sensitivity fit of the former split), Western Indian Ocean (+ Central Indian Ocean Islands, Indian shelf, Bay of Bengal), Red Sea & Arabia, NW Pacific, Central Pacific (`Central_Pacific`, same MEOW provinces as the former SW Pacific & E Indo-Pacific), No_model (Tropical Eastern Pacific: DHW forecast and attribution only) → `data/impact_regions.csv` (previous schemes: `impact_regions_2026-10-29.csv`, used by 64/66; `impact_regions_2026-11-05.csv`, split Coral Triangle); surveys via their forecast location. Forecast regions (15) still group products and evaluation (to be aligned) |
| 64_plot_east_africa_madagascar.py | local | EXPLORATORY diagnostic of the East Africa impact model: Madagascar MERMAID sites 2019 vs 2024 (within-year OLS), Madagascar vs rest of East Africa in 2016 and 2024 → `figs/hindcast_validation/east_africa_madagascar_scatter.png` |
| 65_survey_exclusions.py | local | Targeted survey exclusions of the v2 baseline (user 2026-10-29, option (a); reasons in `data_exclusions.txt`): Tanzania Jul-Nov 2024 MERMAID post-peak mortality surveys (86), Madagascar 2016 MERMAID surveys without a pale category (31) → `data/excluded_surveys.csv`; read by 53 and `impact.drop_excluded` (v2 samples of 31/41/44/47/55). GBR Keppel June/Oct 2020 post-peak rounds excluded in bleaching_additions (04_select_gbr) |
| 66_postpeak_sensitivity.R | local | Sensitivity (option b): general post-peak rule (max DHW previous 6/9 months >= 4 and DHW at survey < half of it; + Madagascar 2016 rule), linear slopes per model vs all surveys and the targeted exclusions → `tables/postpeak_sensitivity.{tex,pdf,jpg}`, `model_outputs/postpeak_sensitivity.csv` |
| 67_binned_linear_sigmoid.R → 68_plot_binned_linear_sigmoid.py | local | Main figure for the impact-model choice: shape of the DHW-bleaching relationship per coral reef province on the v2 sample (53's FE, exclusions, 63 regions): binned FE (one rule: candidate edges 1 DHW to 8, 2 DHW to 16, 16-20, >= 20; highest bin with < 30 surveys merged down; x axis to the 99th percentile, >= 12), linear and sigmoid fits (profile-grid starts, sigmoid_fit.R) on the same surveys incl. all additions (panel_additions.R), ΔBIC = BIC(sigmoid) − BIC(linear) from RSS (iid); sensitivity of the former Coral Triangle split → `binned_linear_sigmoid_ct_split.png`; `model_outputs/shape/`, `figs/hindcast_validation/binned_linear_sigmoid.png`, `tables/binned_linear_sigmoid.{tex,pdf,jpg}` (replaces bleaching_additions/exploratory/gbr 21's figure; no Coracle-sample comparison) |
| 70_forecast_regions.py | local + HPC | Forecast regions = coral reef provinces (user 2026-10-30): `region` of `data/location_regions.csv` (and `data/pixel_map.csv` on the HPC) set from 63's coral reef provinces (Tropical Eastern Pacific = `Tropical_Eastern_Pacific`, no "Other"); old regions kept as `region_2026_10_29`. Rerun after 15/16 or 63 |
| bleaching_additions/additions_utils.py | — | Shared rules for all surveys outside the Coracle panel (user 2026-10-30, after `review_external_additions.txt`): post-peak = max DHW of the previous 6 months >= 4 and DHW < half of it (every survey, first visits too; 06 extracts lags -6..5); literal copies (same year-month, <= 5 km, % within 0.5) removed across ALL sources; cross-programme literal copies within a database (<= 0.5 km) = double submissions; programme-name variants merged. Used by the 02/06/07 scripts of bleaching_additions (`keep` of 08's combined file read by 53/67/26 v2). Hawaii ASU December 2019 rounds remain a documented exclusion |
| panel_additions.R | — | All survey additions (GBR, Hawaii, NW Pacific, Atlantic, NOAA CRW, Fiji) from `bleaching_additions/data/additions_surveys.csv` for 53/66/67 (kept site-months with DHW, columns + `addition` + `dataset`); `options(panel_additions=...)` restricts sources, `keep_only = FALSE` all candidates |
| 71_survey_dhw_allyears.py | HPC | Forecast DHW (members 0-24, leads 1-7) and observed DHW at every surveyed location × calendar month for all hindcast years 1986-2025 → `bleach_validation/survey_dhw_allyears.npz` (copy to data/bleach_validation/) |
| 74_benchmark_sources_table.py | local | Sources of the benchmark bleaching dataset (53's sample): sites, surveys, years, DHW and % bleached (range, mean), coral reef provinces and a link per source → `tables/benchmark_sources_table.{tex,pdf,jpg}` |
| 75_bleaching_skill_leaveout.py `<spec> [t30]` | local | Bleaching skill of the leave-out test (after 47 / 41 `l5yo`): LOYO climatology through the impact models, pooled scores and tests by stratum and province, anomaly correlation → `model_outputs/<spec>/l5yo/[t30/]skill_vs_clim.csv`; within-site temporal skill → `within_site_sedi.csv` |
| 98_global_extent_series.py | HPC | Figure 1a: % of reef area with DHW >= 4 / 8 forecast (50% of members 0-24) and observed, every initialisation since 1985 → `skill/global_extent_by_init.csv` (copy to data/skill/) |
| 78_plot_skill_scores.py `[name ...]` | local | All SI skill-score figures and tables in one layout (anomaly correlation, ROC, SEDI, H, F, FAR, bias; 50% rule and tuned k): dhw4 / bleaching10 / bleaching30 × pastonly / leaveout, dhw4_leaveout_initmonth, bleaching30_leaveout_fe_variants, bleaching30_comparison_2016-2024 → `figs/hindcast_validation/v2_mixed/skill/skill_scores_<name>.png`, `tables/skill_scores_<name>.{tex,pdf,jpg}` |
| 80_baseline_adjusted_skill.py `[spec]` | local | EXPLORATORY (user 2026-11-03, new files only): skill of the heat-driven bleaching forecast against baseline-adjusted bleaching (observed minus the zero-DHW baseline of the leave-one-year-out province model: site (or ecoregion-mean site) + ecoregion x month + mean year fixed effects + f(0); >= 10%) vs total bleaching on the same surveys: frequency-matched SEDI aggregate / within season / within province-season / within site, ROC, call allocation across provinces → `model_outputs/<spec>/baseline_adjusted_*.csv`, `tables/baseline_adjusted_skill_<spec>.{tex,pdf,jpg}` |
| 81_climatology_dhw_correlation.py `[spec]` | local | SI table (user 2026-11-03): Spearman correlation across surveyed cells, within province-months, between the climatology and that month's observed DHW (median 0.65): heat stress recurs where sites have warmed more since the ~1988 MMM baseline or are more variable, so the climatology knows much of WHICH reefs bleach within a province → `tables/climatology_dhw_correlation_<spec>.{tex,pdf,jpg}` |
| 83_forecast_exposure_table.py `[init] [spec]` | local | Table (user 2026-11-04): % of forecast locations reaching DHW >= 4 / 8 and heat-driven bleaching >= 10 / 30% at any time in the stats window (lead months 2-7), forecast vs counterfactual, per coral reef province and global, tuned-k and 50% products (19's pixel_metrics) → `tables/forecast_exposure_<init>_<spec>.{tex,pdf,jpg}`; row 'All reef locations' (user 2026-11-09) beneath Global: the same exposed locations as % of all 74,338 reef locations (provinces without a forecast and CoralTemp-gap locations count as not exposed; csv product `<k|p50>_all`) ('not forecast' rows of the other three provinces dropped 2026-12-07, user) |
| 110_risk_level_table.py `[init] [spec]` | local | Risk table (user 2026-12-08; one table, no caption: the user writes it) for DHW >= 4, bleaching >= 10% and >= 30%, cells forecast (counterfactual): % of reef area at > 50% chance (any time in lead months 2-7; > 33% only in the csv since 2026-12-08) and under the tuned k (per month), forecast and counterfactual; rows GBR, Coral Triangle, Western Indian Ocean, NW Pacific and all four together (30%: NW Pacific area counted as not severely bleached; csv also Tropical Atlantic and Global) → `tables/forecast_risk_<init>_<spec>[_noNWP].{tex,pdf,jpg}` (`_noNWP`: NW Pacific in no row or denominator), `model_outputs/<spec>/forecast_risk_<init>.csv` |
| 111_fafr_table.py `[init] [spec]` | local | FAFR table (user 2026-12-08, no caption): GBR, Coral Triangle, Western Indian Ocean and the three together, bleaching >= 10% and >= 30%: % of reef area at risk (P_f >= 0.1) and % of that area with FAFR > 0.5 / > 0.8 (as Figure 4c; csv also as % of all reef area, and Global) → `tables/forecast_fafr_<init>_<spec>.{tex,pdf,jpg}`, `model_outputs/<spec>/forecast_fafr_<init>.csv` |
| 85_plot_forecast_evolution.py `[spec] [rule=k\|p50] [high]` | local | EXPLORATORY (user 2026-11-04): forecast evolution over the 2026/27 El Niño: every initialisation from May 2026 overlaid on one May 2026 - April 2027 axis (19's regional time series; forecast solid, counterfactual dashed, colour = initialisation month, dot = first month), DHW >= 4 \| bleaching >= 10% (`high`: 8 / 30%), global + provinces → `figs/Nino_forecast/<spec>/forecast_evolution_<rule>[_high].png` |
| 86_province_mapping_table.py | local | Table (user 2026-11-05): coral reef provinces (63) ↔ MEOW realms / provinces, ecoregions, forecast locations, benchmark surveys (all / DHW >= 4), model form, in forecast; cross-realm members listed in the caption (Andaman, Eastern Indo-Pacific realm, subtropical margins) → `tables/province_mapping.{tex,pdf,jpg}` |
| 87_fe_skill_variants.py `v2_mixed t30 l5yo` | local | Bleaching >= 30% skill under three treatments of the fixed effects (heat-driven vs total; heat-driven vs heat-driven observed = 75, checked; heat + fixed effects vs total) → `model_outputs/<spec>/l5yo/t30/fe_variants_skill.csv`; plotted by 78; needs 80 |
| 88_obs_nino_dhw.py `[years]` → 89_plot_nino_comparison.py `[spec] [rule=k\|p50] [high] [years=2015,2023]` | HPC → local | Observed monthly DHW (22) at all forecast locations for May-April windows of past El Niños and 2026 so far (`obs_dhw_nino_windows.parquet` → data/); 89 (user 2026-11-05): 85's forecasts of all inits (no counterfactual) with the observed % of locations DHW >= 4 and observed-DHW bleaching >= 10% (impact.py full fit, 19's draws, lead-0 k of 41 allyears) of 2015/16, 2023/24 and 2026 so far (2024/25 dropped: not a build-up; forecasts all one red, observed dashed) → `figs/Nino_forecast/<spec>/nino_comparison_<rule>[_high].png` |
| 90_hindcast_event_series.py `<onset year> [spec]` → 91_plot_hindcast_events.py `<year> [spec] [rule=k\|p50] [high]` | HPC → local | Past El Niños in hindcasts and observations (user 2026-11-05): 90 = for every init from May of the onset year to the end of the verification window (2015: 2015-05..2016-11, 2023: 2023-05..2024-10) and lead 1-7, % of forecast-province locations with DHW >= 4 / 8 and heat-driven bleaching >= 10 / 30% under 19's rules (k: 79 / 41 allyears; p50), members 0-24, full-fit impact models, rng 42 draws; plus observed per target month (lead-0 k) → `hindcast_event_<year>_<spec>.csv` (copy to data/; 8 CPUs, ~12 min); 91 = 89-style figure per event (hindcasts red, observed dashed) → `figs/hindcast_validation/<spec>/hindcast_event_<year>_<rule>[_high].png`; `dhw` / `bleaching` modes (user 2026-11-05, candidate main figure): one variable, columns 2015/16 | 2023/24 | 2026/27 (forecast inits May-Oct 2026 from 19, 51 members; observed so far from 89's `obs_nino_region_timeseries_<spec>_<rule>[_high].csv`, so run 89 for the rule first; axis May 2026 - Nov 2027 = same length as 2015/16), all observed black dashed, y ticks only in the left column, one y label on the second row → `hindcast_events_<dhw|bleaching>_<rule>[_high].png`. Caveat: the k product at 30% with observed DHW uses the lead-0 k (NW Pacific 0.07 vs 0.28-0.40 at leads 2-7, tuned at 10%), inflating observed NW Pacific severe bleaching (2023/24 peak 95% k vs 27% p50); p50 compares like with like |
| 92_plot_maps_simple.py `[tag] [spec]` | local | Simplified 2 x 2 forecast maps (user 2026-11-05), DHW left \| bleaching right: a peak DHW (19 peak_DHW = peak over leads 1-7 of the member-median DHW), b peak heat-driven bleaching (impact model of that peak, central parameters), c P(DHW >= 4) over members, d P(bleaching >= 30%) over the 1000 realisations (c, d: stats window leads 2-7); 0.25 deg medians, colours of 12 (OrRd, RdPu, Blues) → `figs/Nino_forecast/<spec>/maps_simple_pixels_<tag>.png`; map centred on 160E (Africa whole) with dark grey dots at reefs without a forecast (Red Sea & Arabia, Central Pacific, Tropical Eastern Pacific) via `mapstyle.py` (user 2026-11-13, shared with 93) |
| 93_plot_attribution_overview.py `[tag] [spec]` | local | Attribution overview (user 2026-11-05), one figure: a map of FAFR for heat-driven bleaching >= 30% (19 FAFR_Bleaching30 over the 1000 realisations, leads 2-7; grey where P_f < 0.1; 0.25 deg medians, Reds as 12), b global exceedance curves of peak bleaching, forecast vs counterfactual (20; 21's exceedance_panel), c FAFR curves for bleaching >= 10 / 30% over the locations at risk = P_f >= 0.1 (the set coloured in a; user 2026-11-05: fixed share, independent of the k / p50 products, which only select locations and shift the curve because FAFR is higher where P_f is low), marks at FAFR 0.5 and 0.8 ("vast majority", dashed; 2026-10: 69% / 79% of 51,258 / 43,185 locations) → `figs/Nino_forecast/<spec>/attribution_overview_<tag>.png`; `ts` (trial, user 2026-11-13): extra top row a-c = forecast (red) vs counterfactual (black) % of locations with bleaching >= 30% of the latest init for the Western Indian Ocean, Coral Triangle, GBR: solid nested k (upper bound), dashed 50% rule (lower bound), two curves without shading (user 2026-11-18, replacing the 5-95% over realisations after the rolling past-only validation 106) → `_ts.png` |
| 94_plot_temporal_skill.py | local | SI: temporal skill (SEDI within cells / sites) for DHW >= 4, bleaching >= 10% and >= 30%, pooled and per province, leave-out test, filled = p < 0.05 with whole years / seasons permuted (all lines; no climatology line, user 2026-12-08) → `skill/temporal_skill.png` |
| 95_plot_attribution_timeseries.py `[dhw\|bleaching] [spec] [rule=k\|p50\|kn] [high]` | local | SI attribution time series (user 2026-11-05): the 2026/27 column of 91's `hindcast_events_*` (global + coral reef provinces), every init May-Oct 2026 forecast (red) and counterfactual (blue; 19's fact / cf of the same rule), observed so far black dashed (89's file), axis May 2026 to the last forecast month; default bleaching rule=kn → `figs/Nino_forecast/<spec>/attribution_timeseries_<dhw\|bleaching>_<rule>[_high].png` |
| 97_plot_nino_forecast_main.py `[bleaching\|dhw] [spec] [rule=kn\|k\|p50] [high]` | local | MAIN forecast figure of the 2026/27 El Niño (user 2026-11-10; validation shown elsewhere): 3 x 2 equal panels (Global + 5 forecast provinces), % of locations with heat-driven bleaching >= 10% (30%; dhw: DHW >= 4 / 8), every init since May 2026 solid red (19, factual), observed dashed: 2015/16 green and 2023/24 blue shifted onto the 2026/27 calendar (90's observed series), 2026 so far black (89's file; run 89 for the rule first); default rule kn `uncertainty` (user 2026-11-11): band (alpha 0.1) for the latest init = 5-95% over realisations (19 rule `realisations`), re-centred on the rule's value because the realisation series is biased low for bleaching; `uncertainty=raw` as is, `uncertainty=rules` (user 2026-11-11) between the rule and the 50% rule (`_unc` / `_uncraw` / `_uncrules`) → `figs/Nino_forecast/<spec>/nino_forecast_<bleaching\|dhw>_<rule>[_high][_unc\|_uncraw].png`; `paper` (user 2026-11-13, **Figure 2** = `bleaching high paper`, styled after `figs/bleaching_forecast_redesign.pdf`): all inits solid red, 50% rule of the latest init dashed red (lower bound), observed lines solid, month-only ticks, no letters / n / notes, legend centred below → `_paper.{png,pdf}` |
| 99_obs_cf_2026.py `[spec]` | HPC | Observed and counterfactual observed 2026 extent (user 2026-11-14, for 100): daily CoralTemp hotspots (04 store) minus slope x dGMT for the 100 bootstrap slope samples (as 05), monthly max DHW from May 2026, bleaching via impact.py (1000 draws, rng 42), rules k / kn / p50 with the lead-0 k (as 89; factual rows reproduce 89 exactly) → `obs_cf_2026_<spec>.csv` (copy to data/; 8 CPUs ~5 min). Counterfactual observed bleaching >= 30% ~0% in Aug-Oct 2026 in WIO, CT, GBR |
| 112_obs_central_2026.py `[region] [first] [last]` | HPC | Press report (user 2026-12-08): % of reef area reaching bleaching >= 10 / 30 / 50% at any time in May-October 2026 from observed DHW, with and without current warming: central estimate (central parameters and slope), and 99's k / p50 rules → `obs_central_2026_<region>.csv` (copy to data/; also `obs_likelihood_2026_<region>.csv` = likelihood per location with / without warming for the press map; its tuned-k row is the header of the press Tropical Atlantic time series, 100_press_data.py; rerun by run_impact_model.sh). Tropical Atlantic >= 30%: central 66% vs 0%, p50 66 vs 0, tuned k 77 vs 2 |
| 100_press_data.py `[tag] [spec]` → press/100_plot_press_figure.py `[init]` | local | Press-release figures (user 2026-11-14, layout after Climate Impact Lab El Nino report Fig. 2; svg elements since 2026-11-30; data hand-off and two rules since 2026-12-02). 100_press_data.py writes EVERY plotted number to `press/<init>/data/` (shared with the press team's graphic designer, README.txt there): `timeseries_<rule>.csv` (province x month x observed / observed_without_warming (Aug-Oct 2026, Tropical Atlantic from May; 99) / forecast / forecast_without_warming (latest init, 19), % of reef area with heat-driven bleaching >= 30%), `headline_<rule>.csv` (peaks), `map_forecast_likelihood.csv` (0.25 deg, % of realisations reaching 30% in lead months 2-7, rule-free), `map_caribbean_likelihood_observed2026.csv` (peak observed DHW May-Oct 2026 and the % of parameter draws reaching 30% at it; since 2026-12-08), both maps with a column `likelihood_without_warming_pct` (drawn in map_*_without_warming, no outline versions; user 2026-12-08), `coral_region_outlines.geojson`; rules p50 (>= 50% of realisations) and kn (tuned k, Figure 2's product). 100_plot_press_figure.py plots only from those files into `press/<init>/figures/` (user 2026-12-08; replaces the folders kn/ and p50/): composite[_high_risk][_outlines], map_indopacific[_outlines], map_caribbean_likelihood_observed2026[_outlines], timeseries_<province>[_high_risk] (4) + legend; plain = tuned k alone ("at risk"), `_high_risk` = tuned k solid + 50% rule dashed ("at high risk"); the 50% rule is never plotted alone; y axis "Reefs at risk of severe bleaching (%)". Severe bleaching wording, colour bar "Chance of severe bleaching (%)" in steps of 25% (user 2026-12-08; = the likelihood_pct columns), no "other reefs", observed colour up to the first forecast month. p50 reproduces the 2026-11-30 figures (pixel differences <= 0.25% from rounding; old files in archive/press_2026-11_toplevel_2026-12-02/) |
| press/101_plot_heat_stress_figure.py `[init]` | local | Press version of Figure 1a (user 2026-12-09): % of reef area with DHW >= 4 since 2015, y axis "Reefs exposed to heat stress (%)", observed black, every earlier init light grey (hindcasts, clipped to the last observed month), latest init tab:red; legend "Observed / Hindcast / Forecast heat". Self-contained, plots only `press/<init>/data/heat_stress_timeseries.csv` (written by 100_press_data.py from 98's extent series) → `press/<init>/figures/heat_stress_timeseries.{svg,png}` |
| 103_survey_dhw_expanding.py `fit=<end>\|main` | HPC | Past-only validation (user 2026-11-18): forecast DHW (members 0-24, leads 1-7) at the v2 validation surveys from one expanding-window bias adjustment `fit_2002-<end>` (format of 26 v2's `survey_forecast_dhw_v2.parquet`; `main` must reproduce it) → `bleach_validation/expanding/survey_forecast_dhw_fit_2002-<end>.parquet` (copy to data/bleach_validation/expanding/; 2 CPUs). 57 takes `fit=<end>` too (→ `skill/expanding/fit_2002-<end>/cell_counts/`); driver `submission_scripts/run_expanding_window.sh [ends]` (57 all years + 103 per fit, then 104 / 104 t8) |
| 105_past_only_mixed_fits.R `[cutoffs]` | local | Past-only impact models with the form re-selected on the training surveys (user 2026-11-18): per cutoff (default 2016-2024; surveys < cutoff) and forecast province linear and sigmoid fits, sigmoid where ΔBIC (as 67) < 0 and converged; reproduces v2_mixed exactly on the full sample; ~10 s for all cutoffs → `model_outputs/pastmix_<cutoff>/` (impact.py `pastmix_*` specs), `model_outputs/past_only/pastmix_selection.csv`. Caribbean is sigmoid for every cutoff <= 2024 (linear only with the 2023/24 surveys); GBR and NW Pacific linear only for cutoff 2016 |
| 106_bleaching_skill_pastonly.py | local | Bleaching skill of the past-only test, >= 10% and >= 30% (test years 2016-2024: fit_2002-(Y-1) DHW, pastmix_<Y> models, k and climatology of earlier years), and the leave-out test on the same years → `model_outputs/past_only/t<10\|30>/{skill_vs_clim.csv,surveys.parquet}` |
| 108_plot_skill_overview.py | local | **Figure 1**, versions `skill_overview_pastonly` and `skill_overview_leaveout`: a reef area with DHW >= 4 (98), b-d SEDI for DHW >= 4, bleaching >= 10% and >= 30%, 50% rule and tuned k, climatology, significance |
| 55_bias_decomposition.py | local | Frequency bias of heat-driven bleaching >= 10% (observed DHW, LOYO) for coracle_v1 / v2_linear / v2_mixed by survey source and region → `tables/bias_decomposition.jpg` |
| 48_obs_hotspot_monthly.py | HPC | Observed CoralTemp monthly-mean hotspot (SST − MMM) at all locations 1985–2024 (from 17's daily files) → `PIXEL_DIR/obs_hotspot_monthly_1985_2024.nc` (wrapper `run_48_obs_monthly.sh`) |
| 49_hindcast_sst_variability.py `<part>` | HPC | Hindcast SST interannual SD (single member, members 0–24, inits 1985–2023) per init month × lead → `PIXEL_DIR/hindcast_sst_var_part<k>.nc`; reads parquet in batches, 1 CPU / 1h15 (`run_49_variability.sh`; submit from a clean shell) |
| 50_east_africa_diagnostics.py [init] → 51_plot_east_africa_diagnostics.py | HPC → local | Why counterfactual exposure stays high in East Africa (= Western Indian Ocean coral reef province; forecast provinces only, labels as Figure 1, since 2026-11-04): CF hotspot = climatology (48) + forecast anomaly − attribution shift (slope × ΔGMT), per region/month, past El Niño anomalies, hindcast/obs SD ratio (49) → `OUT_DIR/ea_diagnostics/{monthly,pixels,sd}.csv` (copy to `data/ea_diagnostics/`) → `figs/Nino_forecast/east_africa_diagnostics.png`; after 48 and all 49 parts, 4 CPUs / 45 min |

`submission_scripts/run_forecast_sites.sh <init> [dGMT end year]` runs 05→06→08→09 at the sites.
New initialization (2026-11 onwards): download the daily CoralTemp hotspots on the internet login node
(`ssh bsc400019@n4login0.bsc.es`, curl from NOAA STAR into `CORALTEMP_DAILY_DIR`), set `coracle_utils.LATEST_INIT` (defaults of
83/92/93, `NINO_INITS` of 85/89/91/95), push, then `submission_scripts/run_new_init.sh <init>` (HPC 04 → 05 pixels, 22 →
19/20/88/99, then local paper and press figures and tables; hindcast validation unchanged; other views: run_additional_diagnostics.sh).
All reef locations: `run_forecast_pixels.sh <init> <part 1-8>` (05 with locset `pixels<k>`), then
`19_pixels_aggregate.py <tag>` and locally `12_plot_maps.py <tag> pixels` (binned to 0.25°). Tag format:
`<init>_dGMT<endyr>_<preinit source>`, e.g. `2026-10_dGMT2025_coraltemp`. Large outputs:
`/esarchive/Coracle/forecast_attr/`.

## Data
- Forecasts: `/esarchive/Coracle/forecast_sst/{sst,dhw}/initialization=YYYY-MM/part-0[1-8].parquet`
  (74,338 reef locations, 10k per part; 51 members from 2017, 25 before; 215 daily leads, 7 months).
  See `forecast-readme.docx`. Read with `pyarrow.dataset` and always filter before loading (one SST
  init ≈ 30 GB in memory).
- Observed CoralTemp hotspots: archive monthly files to 2025-10 in
  `/esarchive/obs/noaa/coraltemp/daily/hotspot/`; daily downloads from 2025-11 in
  `/esarchive/Coracle/climate_data/coraltemp_hs/original/` (downloaded by the user on an internet
  login node; compute nodes have no internet).
- Coracle inputs: `~/Coracle/` (bleaching CSVs, `ct5km_climatology_v3.1.nc`, `ERA5_GMT.nc`),
  `/esarchive/Coracle/GMT_attr_stats/slopes.nc` (central slopes).

## Decisions (agreed with the user)
- Benchmark bleaching dataset (user 2026-10-30): `data/benchmark_bleaching_panel_v2.csv`, written by 53 = the exact v2
  fitting sample (Coracle population surveys + bleaching_additions via panel_additions.R, targeted exclusions applied; column
  `dataset` = source, `region` = coral reef province); the v2 validation sample (26 v2, `data/bleach_validation/surveys_v2.csv`)
  is Coracle allpop + the same additions (24,938 surveys). Sources and rules: `data_sources_search.md`.
- Regions since 2026-10-30: forecast regions = coral reef provinces (70). Earlier (kept as region_2026_10_29): MEOW-based (15).
  Since 2026-11-06 (user, after discussion with colleagues: aggregation should follow MEOW): one `Coral_Triangle` province (the
  `Coral_Triangle_S` / `Coral_Triangle_NE` split by ecoregion of 2026-10-30 is dropped) and `Central_Pacific` "Central Pacific" (renamed
  SW Pacific & E Indo-Pacific, membership unchanged). Rerun driver `submission_scripts/run_provinces_rerun.sh`; previous outputs in
  `archive/provinces_2026-11-05/` and on the HPC `forecast_attr/archive_provinces_2026-11-05/`. 19/20 read regions
  from `data/pixel_map.csv`, so regions can change without rerunning 05. Results and numbers in this file dated before 2026-11-06 refer to the split.
  Older scripts on 07's scheme (10, 34, 42, 66, bleaching_additions/exploratory/gbr) keep `SW_Pacific` = its different ecoregion list.
  Effect of pooling (2026-10 init, lead months 2-7; old = location-weighted mean of the two parts): Coral Triangle bleaching >= 10% k 72 -> 77%, p50 44 -> 63%; >= 30% k 49 -> 59%,
  p50 41 -> 44%; global >= 10% k 80 -> 82%, p50 64 -> 74%; >= 30% k 58 -> 64%, p50 52 -> 54%; DHW and the other provinces unchanged. Cause: the former N. & E. part (A = 14%) now uses the pooled curve
  (A = 71 +- 29, x0 = 7.2 +- 2.8, only 24 surveys at DHW >= 8). Validation in the former parts, surveys, leads 1 / 4 / 7, LOYO k: N. & E. >= 10% SEDI 0.18 / 0.13 / 0.12 -> 0.50 / 0.43 / 0.41 (bias 1.05-1.09 -> 1.14-1.27);
  >= 30% previously never called, now SEDI 0.68 / 0.64 / 0.76 but bias 1.78 / 1.58 / 1.08 (36 events only); S. >= 10% SEDI 0.71 / 0.71 / 0.68 -> 0.68 / 0.72 / 0.63. Pooled scores (75, 76) essentially unchanged.
- Coracle attribution = fixed source of the bleaching data and impact model (user 2026-11-26 / 2026-11-30): `v2_mixed` is now the model of
  ../Coracle (3_impact_model/08_parameter_draws.R lag2) on its benchmark panel (../Coracle/data/benchmark_bleaching_panel_v2.csv, rules of
  2026-11-28: one 5 km duplicate rule, post-peak rule also on GCBD/MERMAID; copied to data/ by 109): 109_impact_models_coracle.R refits it
  here (identical full fits and covariances, checked) and adds the LOYO fits and fixed effects; Conley 150 km (year clusters for NW Pacific
  and where not positive definite); CoTW ecoregion x month FE; Central Pacific / Red Sea on DHW lagged 2 months (both outside the forecast,
  so impact.py never applies the lag). impact.py draws on (logit A, x0, log s) as Coracle. Validation sample = every survey of that panel
  (26 `coracle`, written as surveys_v2.csv etc.; 23,825 surveys vs 24,520 before), then 71, 103 l5yo / main / every expanding fit, 105
  (Conley 150 km). 53 / 63 / 65 / 67 / bleaching_additions are superseded for the models (kept for history). NW Pacific is now A = 25,
  x0 = 3.4 (heat-driven bleaching levels off at ~25%; some LOYO folds return to the old A = 100, x0 ~ -3 optimum). Previous outputs:
  `archive/pre_coracle_2026-11-30/` (local), `forecast_attr/archive_pre_coracle_2026-11-30/` and `~/Coracle_forecast/archive_pre_coracle/` (HPC).
  Effects (2026-11-30, 2026-11 init, table 83, % of reef area, leads 2-7): bleaching >= 30% p50 global 58 -> 44% (Coral Triangle 61 -> 37%:
  not the central curve (heat-driven 30% at 7.2 vs 6.85 DHW) but its precision: Conley SE of A 59 vs 29, x0 5.1 vs 2.8, s 4.0 vs 2.1, so
  >= 50% of draws reach 30% only from ~11.7 DHW (before 7.2; logit-A draws add ~2.6 DHW of it); cause = the CoTW ecoregion x month FE
  (MEOW ecoregions on the new panel: SE of A 35; survey changes and the 150 vs 200 km cutoff ~no effect): the plateau rests on 24
  surveys at DHW >= 8 in 7 ecoregion-month cells (2016 Christmas Island / Cocos Keeling / Lesser Sunda / far northern GBR)), k global 66 -> 62%; >= 10% unchanged except NW Pacific (k 32 -> 17%); NW Pacific >= 30% 0% (p50).
  Validation (L5YO, bleaching >= 30%, tuned k SEDI leads 1 / 4 / 7): 0.67 / 0.55 / 0.47 (before 0.69 / 0.54 / 0.46); the LOYO climatology
  improved (pooled 0.14 -> 0.18, Coral Triangle -0.14 -> 0.25), so leads 4-6 are no longer significant (p 0.06-0.08; before leads 0-5, 7).
- Parameter draws stay in the 50% rule (user 2026-11-30): p50 = >= 50% of the 1000 realisations (member x slope x impact-parameter
  draw), i.e. both the forecast and the impact-model uncertainty are propagated (a key methodological step). Consequence: p50 is a
  lower bound where the curve is poorly constrained (Coral Triangle >= 30%: 37% of area, from ~11.7 DHW instead of 7.2).
- Impact-model fixed effects kept as Coracle's (user 2026-11-30): site + year + CoTW ecoregion x month. Checked per forecast province
  (scratch refits): heat-driven bleaching at 4 / 8 DHW ~unchanged with month-only or site + year FE (ecoregion x month mainly costs
  precision of the Coral Triangle plateau); without year FE (= province-year shocks: El Nino co-stressors such as irradiance / low sea
  level, cyclones, floods, disease, survey changes; they absorb 31-90% of the DHW variation) the curves move both ways (8 DHW: GBR 50 -> 55%,
  NWP 25 -> 41%, WIO 45 -> 32%, Caribbean 31 -> 28%, CT 36%), so year FE stay: attribution needs the DHW-specific effect.
- Aggregation weights (user 2026-11-26, as the Coracle attribution): every "% of locations" of the forecast products (19, 20, 21/35/93
  FAFR curves, 83, 89, 90, 99 -> figures 09, 85, 91, 95, 97, 100) is a % of coral reef AREA = Allen Coral Atlas benthic class Coral/Algae
  area per location (`data/reef_area_locations.csv`, copied from ../Coracle/data/ (made by its 1_reef_locations_sst/09_reef_area_aca.py),
  also on the HPC; `coracle_utils.reef_weights`; 0 where no Coral/Algae is mapped: 56,620 of 74,338 locations > 0). Before: unweighted
  location counts (`FORECAST_WEIGHT=cells` reproduces them; outputs of 2026-11-26 in `archive/cells_2026-11-26/` and on the HPC
  `forecast_attr/archive_cells_2026-11-26/`). Forecast-province area shares: CT 57, Caribbean 20, WIO 14, NWP 5, GBR 4% (locations:
  55 / 22 / 10 / 6 / 8%). Effect (2026-11 init, peak over leads 2-7, kn): global bleaching >= 30% 60 -> 63% (cf 17 -> 21), >= 10% 67 -> 70%;
  WIO cf >= 30% 72 -> 58%; NWP >= 30% 23 -> 13%; Caribbean 20 -> 25%. The hindcast validation stays cell by cell (each cell one forecast).
- Location sets: 4,473 Coracle sites with slopes (`sites`), and 73,064 of the 74,338 forecast
  locations (`pixels1`–`pixels8`; 1,274 with recurring CoralTemp gaps, mostly Persian Gulf, dropped).
  Pixel slopes at the sites reproduce Coracle's site slopes exactly.
- Uncertainty: N_REAL = 1000 realisations, each one ensemble member (cycling) × one slope sample
  (each used 10×) × one impact-coefficient draw. Not fully crossed. Factual stats use the 51 members.
- Exposure: threshold reached at any point in ≥50% of members (forecast) or realisations
  (counterfactual). Attributable = exposed in forecast but not counterfactual.
- Bleaching maps/tables use the **global** impact model; regional models are a sensitivity test. Stage 4 (user 2026-10-30):
  the forecast with the new baseline `v2_mixed` (19/09/12/52/62 with a spec argument) is in `figs/Nino_forecast/v2_mixed/`
  (time series + GIF, combined attribution maps, monthly forecast maps + GIF, exceedance/FAFR curves 21/35).
  Two forecast products (user 2026-10-30), separate figures / GIFs with suffix `_p50` / `_k` (09, 21, 35, 52; 19 `rule` column):
  p50 = location counts where >= 50% of members / realisations reach the threshold (conservative, fewer false positives);
  k = bleaching where the fraction of realisations reaches the k tuned per coral reef province and lead on all hindcast years
  (41 allyears k for bleaching, 79 allyears k for DHW since 2026-11-02; expected frequency; no uncertainty shading). The old
  realisation-count time series (rule "realisations") is biased low for bleaching (pooled-member frequency bias 0.45-0.8)
  and is kept in the csv only. Bleaching thresholds 10% / 30%, both over all forecast locations and with the k tuned at 10% (user 2026-11-03). Severe
  threshold 30% since 2026-11-05 (was 40%; user: consistent with the wider literature, e.g. Hughes et al. on the GBR); validation
  of the severe threshold in `t30/` (`t40/` outputs are superseded).
  Third product (user 2026-11-05, for comparison with k and p50): nested k, rule `kn` (19, 89, 90, 91, 09, 52, 85; 75/78 `P3`):
  bleaching >= 30% where the fraction of realisations reaches the k tuned AT 30% (41 t30 allyears / LOYO, `model_outputs/<spec>/t30/`,
  copied to the HPC) AND the location is exposed at 10% (10% k), so the 30% share never exceeds the 10% share; identical to k at 10%
  and for DHW. Validation at 30% (leave-one-year-out): frequency bias ~1 at all leads (k at 10%: 0.89 -> 0.48, p50: 0.68 -> 0.09
  from lead 1 to 7), SEDI 0.70 / 0.53 / 0.47 at leads 1 / 4 / 7 (k at 10%: 0.72 / 0.55 / 0.41); nesting binds for <= 3% of yes calls.
  Also removes the observed-DHW NW Pacific inflation of the k product (lead-0 k).
  Over-forecasting in big events (diagnosed 2026-11-05 from 90's event series and 75's survey bias; open, decision later):
  GBR = rule-driven: DHW >= 4 near observed (hindcast/obs 0.9-1.3 in the Jan-May 2016 / 2024 peaks), DHW >= 8 under at long leads,
  but bleaching >= 10% with k 1.3-1.85 in 2016 (low GBR k 0.08-0.17 at leads 3-7, tuned to bias 1 over mostly quiet years ->
  over-calls in event years, under-calls otherwise; surveys: GBR|El Nino k bias 1.2-1.4 at leads 4-6, 0.63-0.76 at leads 0-2;
  p50 the reverse). S. Coral Triangle = DHW-driven in 2023/24 only: DHW >= 4 hindcast/obs 1.3-1.9 at leads >= 3 under both rules
  (DHW >= 8 up to 2.8; no DHW bias in 2016; surveys CT_S|El Nino ~unbiased), amplified by its step-like sigmoid (s = 0.29 at
  ~5 DHW); worth passing to the forecast colleague (per-event bias adjustment). Implication: k likely overstates the strongest
  provinces in 2026/27 (GBR ~100%, S. CT ~80% at >= 10% by early 2027), p50 is a lower bound. Option discussed, NOT adopted (user
  2026-11-05: too few events, cf. per-province El Nino skill tests): k tuned separately for El Nino target months, which would need
  leave-one-event-out scoring.
  Forecast provinces (user 2026-11-03, `coracle_utils.FORECAST_PROVINCES`, used by 19/20/09/21/35/62/24/76 and via
  `impact.NO_BLEACHING` by the bleaching validation): GBR, Tropical Atlantic, NW Pacific, Coral Triangle,
  Western Indian Ocean. Dropped from DHW AND bleaching forecasts and validation, so both share one set of locations: Tropical
  Eastern Pacific (no bleaching model), Red Sea & Arabia (bleaching model predicts ~0) and Central Pacific
  (bleaching skill no better than the climatology at seasonal leads).
  Rerun 2026-10-30 after the additions review (driver `submission_scripts/run_v2_validation_forecast.sh`, ~30 min).
  Open (next week): global bleaching panel label shows all locations (denominators: locations with a model, 58,587 for
  10%, 40,745 for 40%; resolved since the forecast provinces (2026-11-03): both 58,587); counterfactual bleaching in the k product where the
  counterfactual DHW is ~0 (low k); NW Pacific sigmoid (x0 = -2.6) gives bleaching at low DHW; empty bleaching panels of
  no-model regions; spatial cross-validation; captions.
  In the v2 combined maps (12 with spec) panels d and h show attributable peak DHW / bleaching as % of the forecast peak
  (user 2026-10-30; ratio of medians per 0.25° cell, grey where peak < 1 DHW / 2% bleaching); coracle_v1 maps keep absolute values.
  Bleaching levels use a zero-DHW baseline (state this in captions).
- FINAL skill-test figure set (user 2026-11-20; clean-up of the same day): DHW >= 4 and bleaching >= 30% only, the two independent tests
  only. `submission_scripts/run_skill_figures.sh` makes all of them: Figure 1 `skill_overview_L5YO+pastonly.png` (108); leave-out:
  `l5yo/skill_scores_dhw.png`, `l5yo/t30/skill_scores_bleaching.png` (78), `l5yo/skill_breakdown_SI.png` (94), `l5yo/skill_scores_dhw_initmonth.png`
  (96), `l5yo/t30/skill_scores_fe_variants.png` (87); rolling past-only: `past_only/skill_scores_{dhw,bleaching}.png` (78 pastonly), all under
  `figs/hindcast_validation/v2_mixed/`. Bleaching rule at 30% = k tuned at 30% (not nested; nested k identical to 2 decimals in the
  validation); the forecast products (19's `kn` for Figure 2) are unchanged. Removed scripts: 60, 77, 82, 84, 101 (py + R), 102, 107,
  pastonly_plot.py (git history); every other skill figure / table (static bias adjustment, 10%, DHW >= 8, frozen and linear past-only,
  t20 / t40, v2_linear, coracle_v1 tuning plots) moved to `archive/` under the same paths. Static v2_mixed 47 / 41 / 75 still run
  (run_v2_validation_forecast.sh): forecast k (41 allyears) and the reference rows of 106.
- Two independent hindcast tests (user 2026-11-20, after discussion with Andreas; the forecast itself is unchanged): (1) rolling
  past-only (expanding-window bias adjustment + past-only impact models, k, climatology; below) and (2) leave-out: Andreas's
  leave-5-years-out bias adjustment `/esarchive/Coracle/forecast_sst/leave_5_years_out/dhw/` (each init year adjusted without the 5 years
  centred on it; inits 1985-01..2025-12; `coracle_utils.L5YO_DIR`, `fit=l5yo` / argument `l5yo`) with the leave-one-year-out impact models, k
  (re-tuned on the L5YO DHW) and climatology. Driver `submission_scripts/run_l5yo.sh` (HPC: 23/24, 57 -> 76 nosite [t8], 103 fit=l5yo; copy
  to data/skill/l5yo/, data/bleach_validation/l5yo/), then locally 47 / 41 / 75 `v2_mixed [t30] l5yo` (-> model_outputs/v2_mixed/l5yo/[t30/]),
  59 l5yo, 78 `v2_mixed [t30] l5yo` (-> figs/hindcast_validation/v2_mixed/l5yo/), 108 `v2_mixed l5yo`. Past-only counterpart of 78: `78 v2_mixed
  pastonly` (104 design `rolling_strata`, 106 per-survey predictions; 2016-2024, no tests) -> figs/hindcast_validation/v2_mixed/past_only/.
  Results (2026-11-20): DHW >= 4 tuned-k SEDI leads 1 / 4 / 7 L5YO 0.97 / 0.75 / 0.72 vs static 0.97 / 0.79 / 0.77 (hit rate 0.89 / 0.53 / 0.50
  vs 0.90 / 0.58 / 0.55); bleaching >= 30% nested-k SEDI L5YO 0.69 / 0.54 / 0.45 vs 0.70 / 0.53 / 0.47, anomaly correlation ~ unchanged (6 of
  24,520 surveys lack L5YO forecasts at some lead).
- Past-only validation (user 2026-11-18, 103-106; the frozen design, 101/102/107 and the linear sensitivity were removed 2026-11-20, results below kept as history): Andreas's expanding-window bias adjustments `/esarchive/Coracle/forecast_sst/expanding_window/dhw/fit_2002-<end>/`
  (end 2015-2024, fit 2002-2015 added 2026-11-19 for test year 2016; every fit holds every init 1985-2026, same method and reference observations as the main product). Frozen rule: one
  fit per start year (Y0 uses `fit_2002-(Y0-1)` for training reforecasts and test forecasts), not rolling. Impact-model form re-selected by
  ΔBIC on the training surveys (105). Target stays heat_driven_obs (full-fit baseline). Members 0-24 throughout. Fit boundary (Andreas
  2026-11-18): "fit 2002-2016" uses the CoralTemp observations of 2002-2016 and bias-adjusts all years, so every target month from Y0-01
  is out of sample at every lead (`coracle_utils.PAST_ONLY_TEST = "target"`; "init" = stricter variant). Fit 2002-2015 delivered
  2026-11-19 (rolling test year 2016); open (asked Andreas): fits 2002-2017/19/21/23 for the frozen start rows 2018, 2020, 2022, 2024.
  ROLLING design (user 2026-11-18, MAIN, closest to the operational product; replaces frozen as the main presentation): every test year
  Y forecast with fit_2002-(Y-1), pastmix_Y impact models, k and climatology from years < Y, scored on year Y only; pooled row (one
  contingency table over all test years) + one row per year (bleaching: years with < 30 events only in the pooled row) → 104 `design`
  column, 106 default (`frozen` = old expanding windows), 107 default; `past_only_rolling_{dhw,bleaching}[...].png`, per-survey
  predictions `model_outputs/past_only/bleaching_rolling_surveys.parquet`. Update 2026-11-19 with fit 2002-2015 (test year 2016 added): DHW >= 4 pooled
  2016-2025 SEDI leads 1 / 4 / 7 past-only 0.97 / 0.79 / 0.77 vs main 0.97 / 0.81 / 0.78; 2016 alone 0.95 / 0.81 / 0.82 vs 0.96 / 0.84 / 0.81
  (DHW >= 8: 0.97 / 0.63 / 0.64 vs 0.98 / 0.71 / 0.65); bleaching >= 30% pooled 2016-2024 (8,316 surveys, 2,348 events; 2016: 848 events of
  2,398) past-only 0.78 / 0.44 / 0.44 vs main 0.69 / 0.50 / 0.42, 2016 alone 0.77 / 0.51 / 0.46 vs 0.76 / 0.61 / 0.51 (past-only bias up
  to ~1.5 at leads 4-7). Rolling results (2026-11-18, fits 2016-2024): DHW >= 4 pooled
  2017-2025 SEDI leads 1 / 4 / 7 past-only 0.97 / 0.79 / 0.77 vs main 0.97 / 0.81 / 0.78 (climatologies 0.47), per year at most ~0.07
  below main; bleaching >= 30% pooled 2017-2024 (5,918 surveys, 1,500 events; 2017: 689, 2020: 454, 2023: 263, 2024: 48, other years
  < 30) past-only 0.79 / 0.38 / 0.39 vs main 0.67 / 0.42 / 0.35 at leads 1 / 4 / 7 (climatologies ~0.15-0.2), ROC past-only >= main at
  most leads; per year within-year scores (which sites): 2017 both collapse at leads 3-5 (GBR Feb-Apr surveys from Oct-Jan inits, hit
  rate ~0.1), 2023 saturated (86% of surveys events, ROC ~ climatology), 2024 past-only ROC 0.67-0.88 vs main 0.35-0.77; linear
  sensitivity ~ identical.
  Results (2026-11-18, "target" rule, fits 2016-2024; "init" outputs in `data/skill/expanding/init_rule/`, `model_outputs/past_only/init_rule/`):
  DHW >= 4 SEDI leads 1 / 4 / 7 past-only 0.97 / 0.76-0.83 / 0.73-0.80 vs main 0.97-0.98 / 0.81-0.85 / 0.77-0.82 (bias ~1), climatologies
  0.40-0.51; bleaching >= 30%: past-only ~ main at leads 0-2, lower at leads 3-5 for start years 2017-2020 (lead 4: 0.29-0.62 vs
  0.42-0.73; 2017 row includes the GBR 2017 surveys at all leads), equal or higher at lead 7 (0.16-0.39 vs -0.42-0.35) and from start
  year 2021; long leads low for both after 2021 (saturated 2023/24 Caribbean, bias ~1.5-2); 2024 row: 48 events only.
- Out of scope: validating forecast SST/DHW (colleague) and validating bleaching forecasts.
- Impact model aim (user): Coracle models PEAK bleaching. Post-peak follow-up surveys of an event (recovery /
  mortality rounds, where % bleached is low because the event ended while DHW is still high) are excluded from any
  data added to the panel (bleaching_additions 04_select_gbr: Keppel June/October 2020 rounds). In the Coracle panel only documented cases are
  excluded for the v2 baseline (65, `data_exclusions.txt`: Tanzania Jul-Nov 2024 mortality surveys, Madagascar 2016 surveys
  without a pale category); a general post-peak rule is a sensitivity test only (66). Surveys without prior heat are always kept.
  All surveys OUTSIDE the Coracle panel (user 2026-10-30): the general half-of-6-month-peak rule applies (bleaching_additions/additions_utils.py,
  `data_exclusions.txt` 2.5), so the survey DHW still measures the heat the corals experienced.

## Terminology and figures
- "Coral reef provinces" (user 2026-11-03) = the groups of MEOW provinces of 63 used for the impact models, forecast
  products and evaluation (formerly "impact regions"; the paper text explains where provinces are combined or the Coral
  Triangle split). Use this term in all figures, tables, captions and comments; code identifiers keep `region`
  (`impact_regions.csv`, `region` columns, `skillplots.rlab`).
- "Moderate bleaching" = heat-driven bleaching >= 10% (user 2026-12-08, y axis of the past El Nino figures, 91; includes severe, so define it in captions).
- "Severe bleaching" (user 2026-11-30) = heat-driven bleaching >= 30% of colonies, in all figures, tables, captions and press material;
  never "mass bleaching" for this local >= 30% impact. "Mass bleaching" is fine for widespread / global exposure (user 2026-12-08, e.g. the press report title).
- Press report (Google Doc "Coral Bleaching Forecast", id 1TmjAk_rIeCWNQomt09fDwVRpu3ulB6mGhLrHUiFHt4g; regions GBR, Coral Triangle, Western Indian Ocean, plus the observed Tropical Atlantic 2026): wording proposed by the user
  2026-12-08: "at risk of bleaching" = tuned k; "at least a 50% / 33% chance" = fraction of realisations (110). NB the "at risk" of 93 / 111 (FAFR) is P_f >= 0.1.
  Tropical Atlantic 2026 (user 2026-12-08, final): tuned k as everywhere ("at risk", lead-0 k = 0.08 calibrated with observed DHW): 77% of reef area at any time in May-October 2026, 2% without current warming; NOT the
  central estimate (66 / 0). The 2% without warming lies entirely in the eastern Atlantic (Canary Islands to Senegal, 79 locations), none in the Caribbean map. Press maps of the Caribbean = likelihood of severe bleaching from observed DHW May-October 2026 (`map_caribbean_likelihood_observed2026`); the central-estimate and forecast maps were dropped.
- "Fraction of attributable forecast risk" (FAFR) = 1 − P_cf/P_f, computed where P_f ≥ 0.1 — a
  term we are coining; "Attributable peak bleaching"; "current warming" for the removed ΔGMT.
- All figures 183 mm wide (Nature double column), 7 pt text, 8 pt bold panel letters: use
  `figstyle.py` (`WIDTH`, `LETTER`, `apply()`). Maps follow Coracle: Equal Earth (central_longitude=180), light grey land, white ocean, cropped 40S–40N with an outline following the projection edge; combined forecast (left) | attribution (right) figure, 4 x 2 (maps_combined_*): peak month | exposure categories; peak DHW | attributable DHW (same scale); P(DHW>=4) | FAFR DHW>=8; peak bleaching | attributable bleaching (same scale).
- In-figure text is limited to axis, colourbar and legend labels and panel letters; explanations go
  in captions. Hollow markers on maps flag a caveat (observed carry-over / non-robust change).

## Paper draft
- Google Doc "Coracle_forecast" (https://docs.google.com/document/d/1KPMmRpiI_Id6upDWsQZbwXl0bAoudEvOANsgUZ50JUo/edit; tabs: main text,
  SI, Bleaching_validation_exploratory, NEW DATA, To do). Methods from "Coral bleaching observations" onwards updated by Claude on
  2026-11-04 as tracked suggestions (data collection as one continuous section, province impact models, validation, forecast products);
  new citations are [Author Year] placeholders for Zotero, BibTeX of the data sources in `bib/bleaching_additions.bib`.
- Editing the doc via the API: use suggestion mode; never insert text directly after a Zotero citation (inserted text inherits the
  citation's link and Zotero then refreshes endlessly); formatting changes to suggested text become suggestions themselves.
  Numbers for the text: table 83 (forecast exposure) and 78's skill tables (`tables/skill_scores_*_{l5yo,t30_l5yo,pastonly}`).

## Gotchas
- Pointwise selection from compressed CoralTemp NetCDF on GPFS is extremely slow: load each daily
  field, then select sites in memory.
- `slopes_boot` has 4,475 sites (sites with NaN hotspots dropped, as in Coracle 07); 05 restricts to them.
- HPC: CDO 1.9.x segfaults on the new CoralTemp files; 1.8.2 runs but mishandles fill values. Use Python.
- pyarrow was installed from a manylinux2014 wheel (HPC glibc 2.22).
- After xarray groupby(year).map(groupby(dayofyear)) the dims are (year, location, dayofyear):
  select days by label (`sel(dayofyear=slice(1,365))`), not by position.
- Pixel per-location metrics (19) use the stats window (lead months 2–7) for exposure/FAFR; site maps
  (11) use the whole forecast.

## Forecast verification (22-25)
- Verifies the provided forecast DHW (monthly max) against observed CoralTemp DHW at all 73,064 cells,
  1985-2026; strata by TARGET month: all / El Niño windows (ONI events extended +6 months: 1996-11-1998-11,
  2009-01-2010-10, 2014-05-2016-11, 2022-11-2024-10) / non-El Niño / each event; fixed 25 members (0-24),
  plus 51 members for the 2023/24 window (gain ~0.01 BSS).
- Cell-level scores (hit rate, false alarm ratio, Brier/BSS vs climatology and vs persistence) are judged
  cell by cell (location matters), then counts are pooled over cells and months; frequency bias is a ratio of
  totals. Pooled El Niño scores are dominated by 2023/24 (50% of observed events) -> report per event.
- Regional % anomaly correlation: % of cells >= threshold (member median) vs observed, across inits; each
  series minus its OWN calendar-month/lead climatology; blank where max observed exposure in the stratum
  < 10% (a shared climatology made near-zero windows correlate ~1 spuriously).
- Persistence baseline = DHW with no heat after initialization. Climatology = per-cell calendar-month frequency.
- Interpretation (user): offsets differ strongly by event (1997/98 over-forecast 2-4x, 2009/10 and 2015/16
  under-forecast, 2023/24 ~unbiased) because the bias adjustment is aligned to 2002-25 / set up for 2023/24;
  the colleague may bias-adjust per event using the 20 prior years. Long-term trend (>20 yr) adds little skill.
- CoralTemp archive lacks 2025-03 (downloaded to the daily folder); the per-day store covers it.

## Skill tests (final, user 2026-11-01/02)
- Reference: the flat leave-one-year-out (WMO-style) climatology for every skill test (DHW: calendar-month frequency of
  the other years; bleaching: observed DHW of the other years through the impact model, 75). Paired year-swap
  permutation, significant above the one-sided 95th percentile. Timing tests (within-site SEDI, anomaly correlations)
  against zero instead: within a site the LOYO climatology only reflects the left-out year / survey month.
- Bleaching validation target (user 2026-11-03): observed HEAT-DRIVEN bleaching, consistent with the forecast product
  f(DHW) - f(0): observed % bleached minus the zero-DHW baseline of the full fit of the survey's province model (site effect
  if the site was fitted on >= 3 years, else the ecoregion-mean site effect; + ecoregion x month effect + mean year effect +
  f(0)); the survey year's own year effect is kept (year-specific signal, and removing it would leak the outcome).
  `impact.heat_driven_obs`, used by 41 (k tuned to these events, also the forecast k product), 47 (`y`, `obs_adj`) and 75.
  Exploratory comparison with total bleaching and leave-one-year-out baselines: 80.
- Main score: SEDI (warning decision; ROC also ranks by climatological heat). Rules: 50% agreement and k tuned per region
  and lead to frequency bias 1 (probabilities themselves are not recalibrated: BSS not significant, user decision).
- El Niño strata (user 2026-11-11): keep the four moderate-to-strong events (windows 1996-11..1998-11, 2009-01..2010-10, 2014-05..2016-11,
  2022-11..2024-10) as the closest analogues of 2026/27; smaller El Niños (2002/03, 2004/05, 2006/07, 2018/19) are NOT added.
- Swap blocks (82, user 2026-11-04): whole years kept; Indo-Pacific provinces are correlated within years (2016/17), so
  province-year or basin-year swaps would be anti-conservative and change significance little anyway (noted as an option).
- Significance markers only where the test can be calibrated (memory): no markers for per-region
  within-season scores (a few seasons hold most events). Exception (user 2026-12-08): the temporal-skill figure (94) shows markers for bleaching per province too, with the few seasons stated in the caption.
- Cleanup 2026-11-02: superseded skill scripts (25, 28-30, 32, 33, 38-40, 43-46, 54, 56, 58, 72, 73) removed (git
  history); their outputs moved to `archive/` (gitignored, same paths). The findings below (26-31) are from those
  earlier analyses.

## Bleaching validation (26-31)
- Decision (user): validate with threshold-free ROC area, not hit rate / false alarms (a 10% cut-off on
  heat-driven, zero-baseline bleaching under-calls bleaching even with observed DHW). Threshold-based
  products (bleaching >= 10/20%) are thresholds on MODELLED heat-driven bleaching — say so in captions.
- figs/bleaching_r2_forecast.png = compact validation figure: a within R², b DHW coefficient (panel, refit
  per lead), c pooled ROC area (all / El Niño / non-El Niño). Forecasts retain the observed-DHW skill to
  ~lead 5 (R², coefficient) and ROC 0.68-0.69 vs 0.70 (El Niño 0.74-0.76 vs 0.77) out to lead 7;
  d ROC within regions (7 MEOW regions, CT split, "Other" excluded, all years: WHEN reefs bleach) and within
  years (18 years: WHERE reefs bleach). Dashed = climatological reference (site x calendar-month mean DHW over
  ALL years, same score for every survey; strata differ only because evaluated on different survey subsets):
  pooled 0.61 (El Niño 0.675, non 0.56); within regions 0.61 -> obs 0.68, forecasts 0.67-0.69 to lead 7;
  within years 0.58 -> obs 0.61, forecasts ~0.60. Message (user): skill is temporal/regional (which years and
  regions bleach), not reef-by-reef -> read maps as regional patterns.
- Lead 1 > observed DHW (within regions, +0.012, significant) is due to the 25-member ENSEMBLE MEAN smoothing
  noise: single members 0.676 < obs 0.679. Ensemble mean also carries long-lead skill (lead 7: 0.674 vs 0.623
  for single members).
- Case studies (29/30, removed 2026-11-02) had "Other 2016" excluded (heterogeneous region).

