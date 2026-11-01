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
  (`coracle_utils.HINDCAST_END`, `hindcast_only()`; applied in 23 and defensively in 24/32/33/38/40/47); the
  bleaching validation surveys end in 2024. The paper forecasts the current El Niño's impacts from initializations
  2026-05 onwards (May-October 2026 runs of 05 → 19 → 09, tags `<init>_dGMT2025_coraltemp`).
- Figures: `figs/hindcast_validation/` (skill, verification, bleaching validation, exploratory skill scripts) and
  `figs/Nino_forecast/` (time series, maps, FAFR/exceedance curves, impact curves, East Africa diagnostics);
  `figstyle.py` creates both. gbr_external keeps its own `figs/`.

## Where things run
- **Local** (`~/Documents/projects/Coracle_forecast`, source of truth for code): R impact models
  (07), all map/curve/table plotting (10, 12, 14), LaTeX tables.
- **HPC** (`ssh nord4`, `~/Coracle_forecast`): everything touching forecast data (01–06, 08, 09,
  11, 13). Python env: `module load CONDA-FORGE/miniforge3-23.3.1-1; eval "$(conda shell.bash hook)";
  conda activate climate` (non-interactive ssh otherwise gives Python 2.7).
- Sync: local `main` tracks remote `hpc` (`nord4:Coracle_forecast`, `updateInstead`), so
  `git push hpc main` updates the HPC working tree. Never edit code on the HPC. Pull small outputs
  back with `scp`.
- GitHub: `origin` = `git@github.com:maxkotz17/Coracle_forecast.git` (local `main` tracks `origin/main`);
  push to both remotes (`git push origin main && git push hpc main`). Data, figures and `forecast-readme.docx` are gitignored.
- SLURM: `sbatch -A bsc32 -q bsc_es ...` from a clean shell (conda not activated). Request modest
  resources (≤8 CPUs, ≤2 h); big requests sit in the queue for days. Wrappers in `submission_scripts/`. Memory is
  1.88 GB per CPU, so CPUs are often requested for memory: 05 pixels needs ~13 GB (8 CPUs) but only ~3 min per part
  (request 20 min); keep time limits tight so jobs backfill.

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
| 09_plot_timeseries.py | HPC | Regional time series of % sites exceeding thresholds |
| 10_plot_impact_curves.py | local | Regional vs global impact curves (Coracle Fig 1b style) |
| 11_map_data.py → 12_plot_maps.py | HPC → local | Forecast and attribution maps |
| 13_forecast_stats.py → 14_plot_FAFR_curves.py | HPC → local | Summary table, FAFR curves |
| 15_meow_regions.py | local | MEOW ecoregion → region (majority of sites) for all forecast locations |
| 16_pixel_map.py | HPC | Location table for all 74,338 forecast locations → `data/pixel_map.csv` |
| 17_extract_hotspot_pixels.py | HPC | Daily CoralTemp hotspots 1985–2024 at all locations, one file per year |
| 18_bootstrap_slopes_pixels.py | HPC | Central + bootstrap slopes per parquet part (shared seed across parts) |
| 19_pixels_aggregate.py `<tag> [l0 l1] [spec]` | HPC | Combine 8 parts: per-location metrics, regional time series, stats, FAFR curves; `v2_mixed` / `v2_linear`: bleaching via impact.py (models of 53, needs `model_outputs/<spec>/params.csv`, `vcov_*.csv` and `data/impact_regions.csv` copied to the HPC), outputs `*_<spec>.csv` (submit with `run_py_part.sh 19_pixels_aggregate.py <tag> v2_mixed`, 8 CPUs, ~10 min). Spec runs (user 2026-10-30): impact regions, bleaching thresholds 10% / 40% only where the model reaches them (no-model regions excluded from bleaching denominators), bleaching exposure = at any lead month of the window the fraction of realisations >= threshold reaches k(region, lead) tuned on all years (41 `bleaching_agreement_k_regional_allyears.csv`, copied to the HPC); 50% rule kept as `exposed_*_50` |
| 20_exceedance_curves.py `<tag> [l0 l1] [spec]` → 21_plot_exceedance_FAFR.py / 35 `<tag_leads> [spec]` | HPC → local | Per-region figure: exceedance curves (Coracle ED Fig 6 style) + FAFR curves; `v2_mixed`: bleaching via impact.py (draws as 19, levels to 100%), `*_<spec>.csv` → `figs/Nino_forecast/<spec>/` |
| 22_obs_dhw_pixels.py | HPC | Verification: observed monthly DHW, persistence baseline, climatology per part |
| 23_hindcast_counts.py | HPC | Verification counts per year (provided forecast DHW vs obs) per ecoregion/lead, m25 + m51 |
| 24_skill_metrics.py → 25_plot_skill.py | HPC → local | Skill metrics by region/ecoregion/stratum (El Niño windows +6 months) and figures |
| 26_survey_forecast_dhw.py [panel\|allpop\|v2] → 27_bleaching_r2.R → 28_plot_bleaching_r2.py | HPC → local | Bleaching validation: forecast DHW at panel surveys; within R² and DHW coefficient of the impact model with observed vs forecast DHW by lead |
| 31_bleaching_roc_pooled.py → 28 (panel c) | local | Pooled ROC area (bleaching >= 10%) over all population surveys, all / El Niño / non-El Niño, site-resampled CIs |
| 32_dhw_roc.py | HPC | ROC area of forecast DHW exceedance (from 23's probability histograms) per lead/stratum vs climatology; global % of cells per init |
| 33_plot_skill_overview.py | local | Main skill figure: a global % cells DHW>=4 obs vs forecasts by lead; b anomaly corr per region (Fig. 2 regions; no reference lines); c DHW ROC all / El Niño / non-El Niño (per event: figs/dhw_roc_events.png); d pooled and e per-region bleaching ROC; climatology = dashed lines |
| 34_plot_regional_impact_SI.py | local | SI figure on regional impact models: a-f impact curves (10), g-h R² and DHW coefficient by lead (as 28 a-b), i per-region bleaching ROC with regional models (31 regional). Shared panels in `skillplots.py` |
| 35_plot_exceedance_FAFR_regions.py | local | SI: exceedance curves and FAFR curves for all 9 non-global regions (incl. Red Sea, Eastern Indo-Pacific, "Other reefs"), DHW \| bleaching pairs, 2 regions per row; panel functions from 21 (global version = main text) |
| 38_skill_by_start_month.py | local | Fig. 1b/1c stratified by START (initialization) month, 3x4: anomaly corr per region, DHW ROC all/El Niño/non (by target month) vs climatology; inputs scp'd from HPC skill/ (regional_pct_timeseries.csv, roc_hist_*.parquet) |
| 37_loyo_impact_model.R → 31_bleaching_roc_pooled.py loyo | local | Leave-one-year-out refits of the global impact model per survey year → `global_linear_lat_coefs_loyo.csv`; 31 `loyo` scores each survey with the fit without its year (`*_loyo.csv`) plus binary hit rate / FAR / bias in-sample vs LOYO (`bleaching_binary_loyo.csv`) |
| 39_plot_bleaching_roc_loyo.py | local | SI: Fig. 1 d, e with LOYO coefficients (solid) vs in-sample (thin dashed) → `figs/bleaching_roc_loyo.png` |
| 40_yesno_skill.py | local | ROC area + Brier skill score of p (DHW: from the member histograms vs calendar-month climatology; bleaching: from 47, LOYO realisations vs LOYO base rate, so only for loyo_yearboot / tuned) + yes/no scores (SEDI, hit rate, false alarm ratio, false alarm rate F, frequency bias; F added as its own panel in all yes/no figures (40/41/44/46), which are widened to 6/5 x 183 mm (46: 7/6; 40 with BSS: 7/5) — exploratory/SI), all / El Niño / non-El Niño: DHW >= 4 (yes = >= 13 of 25 members; from local roc_hist copies) and bleaching >= 10% (yes = predicted heat-driven >= 10%; from 31 → `bleaching_yesno.csv`) → `figs/yesno_skill.png`; arg `loyo`: bleaching row with leave-one-year-out fits (31 loyo) → `figs/yesno_skill_loyo.png`. Arg `regions` (combinable): per region (Fig. 1e regions + All; bleaching from 31 `bleaching_scores_by_region*.csv`; FAR/SEDI blanked where < 10 yes forecasts). Hollow markers: paired forecast-minus-climatology ROC (and DHW SEDI) not significant; bleaching SEDI not > 0. Args `yearboot` / `loyo_yearboot`: bleaching intervals from resampling survey YEARS (31 `*_yearboot.csv`; 2-5x wider than site resampling — surveys in a year share the heat signal). Metrics in `skillplots.yesno_metrics` |
| 41_tune_bleaching_agreement.py | local | EXPLORATORY (new files only): yes/no bleaching rule = >= k of 1000 realisations (member x coefficient draw, as 19) predict >= 10%; k tuned per lead by LOYO to frequency bias = 1, LOYO coefficients; compares ensemble-mean / 50% / tuned-k rules (SEDI etc., year-resampled) → `bleaching_agreement_*.csv`, `figs/bleaching_agreement_tuning.png`. Tuned k is only 0.01-0.12; also per-region scores of the tuned rule → `40_yesno_skill.py [regions] tuned` (`figs/yesno_skill[_regions]_tuned.png`) |
| 42_bleaching_survey_table.py | local | LaTeX → PDF/JPG table of validation surveys (and ≥ 10% bleached) per region: all, non-El Niño, each El Niño window (from 36's tables) → `tables/bleaching_survey_table.{tex,pdf,jpg}` |
| 43_loyo_fixed_effects.R → 44_baseline_bleaching.py | local | EXPLORATORY (new files only): non-zero bleaching baselines from the LOYO fixed effects (ecoregion-mean site + ecoregion×month + mean year; own-site variant), 50% realisation rule vs zero baseline / tuned k → `baseline_bleaching_*.csv`, `figs/baseline_bleaching.png`. Result: fixes frequency bias (~1, tuned k back to ~0.5) but lowers ROC/SEDI (FE baselines add noise); logistic model = fallback |
| 45_loyo_logit.R → 46_logit_bleaching.py | local | EXPLORATORY (new files only): logistic model P(bleaching >= 10%) ~ DHW + DHW:|lat| + random intercepts site/year/ecoregion×month (mgcv bam; FE logit would drop 74% of panel; glmmTMB not installable: nloptr needs cmake), LOYO; P = mean over member × coef-draw realisations, year effect 0 → `logit_*.csv`, `figs/logit_bleaching.png`. Probabilities ~calibrated (expected/observed 0.82-0.86; El Niño 0.65); ROC ≈ linear; bias-1 threshold stable P ≈ 0.18 |
| 47_probabilistic_skill.py | local | EXPLORATORY (new files only): probabilistic verification with the whole ensemble / all realisations, p = fraction of members (DHW >= 4) or of the 1000 realisations (bleaching >= 10%, LOYO, as 41/44): ROC area of p, Brier skill score vs climatology (DHW: calendar-month frequency; bleaching: LOYO base rate per stratum; DHW fair Brier stored), reliability; pooled member scores (expected contingency: H = mean p over events, F = mean p over non-events, bias = sum p / events, SEDI; = a single random member; suggested by M. Donat) vs the >= 50% rule; one figure with the 40 layout (ROC, BSS, SEDI, H, F, FAR, bias; pooled solid, 50% rule dotted) → `figs/probabilistic_skill.png`, reliability → `figs/probabilistic_reliability.png`; bleaching also per region (for 40 regions). Run before 40 loyo_yearboot / tuned. Bleaching ROC of p is ~0.02 below the ensemble-mean score (p = 0 for 85% of surveys) |
| gbr_external/01-09 | local (05 HPC) | EXPLORATORY, own folder + README (incl. decisions after external review): external GBR bleaching data (AIMS/JCU/GBRMPA/GCBE3), harmonised (% of live colonies), overlap with Coracle; same-type repeat-site surveys (one per site-month, no post-peak rounds) added to the panel with CoralTemp DHW; impact models refit (GBR regional SEs clustered by year) → `gbr_external/figs/impact_curves_regional_<variant>.png`. Data in `gbr_external/data/` (gitignored) |
| hawaii_external/01-06 | local (03 HPC) | Own folder + README: Hawaii Coral Bleaching Collaborative 2014/2015/2019 observations (% colonies / % coral cover bleached; bin-only rows dropped), observed CoralTemp DHW (03), panel additions (04: sites = 0.5 km x harmonised programme x depth band, one per site-month, sites with >= 2 site-months, post-peak repeat rounds excluded, data_exclusions.txt 2.4), slope comparison incl. peak-bleaching and GCBD-linked sensitivities (05/06). Part of the v2 sample since 2026-10-30 (53, 67: 162 site-months) |
| 52_timeseries_gif.py `[spec]` | local | Animated GIF of Fig. 2 (09 `timeseries_pixels_<init>_dGMT2025_coraltemp.png`) across inits 2026-05 onwards, init month above each frame → `figs/Nino_forecast/[<spec>/]timeseries_pixels_inits.gif` (09/12 take `[spec]` after `pixels` → `figs/Nino_forecast/<spec>/`); with a spec one GIF per forecast product (`_k`, `_p50`) |
| 53_impact_models_v2.R | local | New baseline impact models (PLAN_aerial_baseline.md): `v2_mixed` (main; forms user 2026-10-30 after 67/68 with all additions: sigmoid (fixest feNmlm, 0 <= A <= 100, profile-grid starts of sigmoid_fit.R) where Delta BIC favours it = GBR, NW Pacific, Western Indian Ocean, southern and northern & eastern Coral Triangle; linear = Tropical Atlantic (Caribbean), SW Pacific & E Indo-Pacific, Red Sea & Arabia; global sigmoid kept as reference only; regions = groups of MEOW provinces of 63; Tropical Eastern Pacific: no bleaching model; sample incl. panel_additions.R; SE Conley 200 km, year clusters where not positive definite) and `v2_linear` (linear everywhere); targeted survey exclusions of 65 removed; full + LOYO fits, covariances, fixed effects → `model_outputs/<spec>/` |
| impact.py | — | Heat-driven bleaching f(DHW) − f(0) for `coracle_v1` / `v2_mixed` / `v2_linear`, region → model (impact_regions.csv of 63; No_model → "None": NaN bleaching), LOYO parameters, covariance draws. 31 (`loyo <spec>`), 41/44/47 (`<spec>`) take a spec argument (v2 survey sample of `26 v2`; outputs in `model_outputs/<spec>/`, `figs/hindcast_validation/<spec>/`); without it they reproduce the coracle_v1 outputs exactly |
| 54_plot_bleaching_products.py `<spec> [regions] [ci] [t20]` | local | Bleaching products: 50% agreement and k tuned per region (41 `<spec>`: GBR, Caribbean, Coral Triangle, other regions pooled; fixed-effect product dropped, user 2026-10-29) vs Coracle v1: ROC, BSS, SEDI, H, F, FAR, bias by lead, hollow = not significant (56); `regions`: rows all / El Niño / non-El Niño / each impact region with a bleaching model (k per region); `regions elnino`: regional rows within El Niño windows (both versions kept, user 2026-10-30) → `figs/hindcast_validation/<spec>/bleaching_products[_regions].png`, `tables/bleaching_products_<spec>[_regions].jpg`; `t<N>`: bleaching >= N% (41/47/56 `<spec> t<N>`, outputs in `<spec>/t<N>/`; for N > 10 only regions whose fitted response reaches N%, impact.regions_reaching); thresholds used: 10% and 40% (user 2026-10-30). Order: 53 → 31 loyo/41/44 → 47 → 54 |
| 56_shuffle_significance.py `<spec>` | local | Main significance test (user 2026-10-29, after Jacox et al. 2022): skill vs 1000 random forecasts from shuffling survey years within forecast regions (whole years move together; donor survey in the same region and calendar month); significant = above the null's 97.5th percentile (BSS, SEDI also > 0) → `model_outputs/<spec>/shuffle_significance.csv`; used for filled/hollow markers in 54 (54 `ci` = SI version with year-resampled intervals). Needs 47's `survey_prob.parquet` and 41's regional k |
| 57_dhw_cell_counts.py `<year>` → 58_dhw_shuffle.py `<chunk 0-9>` / `combine` | HPC | Cell-level member counts (DHW >= 4, members 0-24) per init/lead/cell; year-shuffle significance (1000 random forecasts in 10 chunks of 100, 2 CPUs / 1 h each: small jobs backfill; 8 CPUs / 2 h waited days) of DHW ROC, SEDI, BSS, all / El Nino / non-El Nino → `skill/dhw_shuffle_significance.csv` (copy to data/skill/) |
| 59_anomcorr_shuffle.py | local | Year-shuffle significance of the regional anomaly correlation (Fig. 1b) → `data/skill/anomcorr_shuffle_significance.csv` |
| 60_plot_skill_overview_v2.py `[spec]` | local | New Figure 1 (replaces 33 for the paper; layout user 2026-11-01): a time series; DHW row b SEDI of the tuned rule (k per region and lead, 76), c anomaly correlation per region (59), d SEDI within region-months (76), all / El Niño / non-El Niño; bleaching row e SEDI of the regional k (75), f pooled region-season anomaly correlation (75), g SEDI within region-seasons (75); filled = significant vs the flat LOYO climatology (one-sided 95th percentile; anomaly correlations vs zero), dashed = climatology → `figs/hindcast_validation/<spec>/skill_overview.png`; arg `sitesedi`: c, f = SEDI within cell-months / sites (76/75; pooled and per region, bleaching regions without markers) → `skill_overview_sitesedi.png` (comparison, user 2026-11-01). Earlier versions (regional El Niño bleaching panels, 40% row, `sig=` options of 56/72) in git history; 40% and per-region bleaching skill → SI (77, 54). Weekend rerun driver: `submission_scripts/run_v2_validation_forecast.sh` (logs in `logs_v2/`) |
| 61_monthly_map_data.py `<tag> ...` → 62_plot_monthly_maps.py `<tag>|gif [spec]` | HPC → local | Monthly forecast maps: ensemble-median monthly DHW per location and lead (61, `data/monthly_maps/`); 6 x 2 maps (lead months 2-7: DHW | heat-driven bleaching, impact model via impact.py, default coracle_v1 → `figs/Nino_forecast/monthly_maps/`; `v2_mixed` → `figs/Nino_forecast/v2_mixed/`) per init and a GIF over inits |
| 63_impact_regions.py | local | One impact-region definition for fitting (53) and applying (impact.py) the impact models: groups of whole MEOW provinces within realms (user 2026-10-30; own model if >= 40 surveys at DHW >= 4 in >= 3 years, otherwise joined to a neighbouring group of the same realm): Caribbean (Tropical Atlantic), GBR, Coral Triangle (+ Sahul / NW + W Central Australian Shelf; separate models Coral_Triangle_S / Coral_Triangle_NE, impact_group = pooled), Western Indian Ocean (+ Central Indian Ocean Islands, Indian shelf, Bay of Bengal), Red Sea & Arabia, NW Pacific, SW Pacific & E Indo-Pacific, No_model (Tropical Eastern Pacific: DHW forecast and attribution only) → `data/impact_regions.csv` (previous scheme: `impact_regions_2026-10-29.csv`, used by 64/66); surveys via their forecast location. Forecast regions (15) still group products and evaluation (to be aligned) |
| 64_plot_east_africa_madagascar.py | local | EXPLORATORY diagnostic of the East Africa impact model: Madagascar MERMAID sites 2019 vs 2024 (within-year OLS), Madagascar vs rest of East Africa in 2016 and 2024 → `figs/hindcast_validation/east_africa_madagascar_scatter.png` |
| 65_survey_exclusions.py | local | Targeted survey exclusions of the v2 baseline (user 2026-10-29, option (a); reasons in `data_exclusions.txt`): Tanzania Jul-Nov 2024 MERMAID post-peak mortality surveys (86), Madagascar 2016 MERMAID surveys without a pale category (31) → `data/excluded_surveys.csv`; read by 53 and `impact.drop_excluded` (v2 samples of 31/41/44/47/55). GBR Keppel June/Oct 2020 post-peak rounds excluded in gbr_external |
| 66_postpeak_sensitivity.R | local | Sensitivity (option b): general post-peak rule (max DHW previous 6/9 months >= 4 and DHW at survey < half of it; + Madagascar 2016 rule), linear slopes per model vs all surveys and the targeted exclusions → `tables/postpeak_sensitivity.{tex,pdf,jpg}`, `model_outputs/postpeak_sensitivity.csv` |
| 67_binned_linear_sigmoid.R → 68_plot_binned_linear_sigmoid.py | local | Main figure for the impact-model choice: shape of the DHW-bleaching relationship per impact region on the v2 sample (53's FE, exclusions, 63 regions): binned FE (one rule: candidate edges 1 DHW to 8, 2 DHW to 16, 16-20, >= 20; highest bin with < 30 surveys merged down; x axis to the 99th percentile, >= 12), linear and sigmoid fits (profile-grid starts, sigmoid_fit.R) on the same surveys incl. all additions (panel_additions.R), ΔBIC = BIC(sigmoid) − BIC(linear) from RSS (iid); Coral Triangle split test → `binned_linear_sigmoid_ct_split.png`; `model_outputs/shape/`, `figs/hindcast_validation/binned_linear_sigmoid.png`, `tables/binned_linear_sigmoid.{tex,pdf,jpg}` (replaces gbr_external 21's figure; no Coracle-sample comparison) |
| 70_forecast_regions.py | local + HPC | Forecast regions = impact regions (user 2026-10-30): `region` of `data/location_regions.csv` (and `data/pixel_map.csv` on the HPC) set from 63's impact regions (Tropical Eastern Pacific = `Tropical_Eastern_Pacific`, no "Other"); old regions kept as `region_2026_10_29`. Rerun after 15/16 or 63 |
| additions_utils.py | — | Shared rules for all surveys outside the Coracle panel (user 2026-10-30, after `review_external_additions.txt`): post-peak = max DHW of the previous 6 months >= 4 and DHW < half of it (every survey, first visits too; 03/05 extract lags -6..5); literal copies (same year-month, <= 5 km, % within 0.5) removed across ALL sources; cross-programme literal copies within a database (<= 0.5 km) = double submissions; programme-name variants merged. Used by the 02/04 scripts of hawaii/nwpacific/Atlantic/noaa_crw_external, gbr_external/05 (`keep` read by 53/67/26 v2) and mermaid_topup/02. Hawaii ASU December 2019 rounds remain a documented exclusion |
| panel_additions.R | — | All survey additions (hawaii_external, nwpacific_external, Atlantic_external, noaa_crw_external, mermaid_topup) for 53/67; `options(panel_additions=...)` restricts sources |
| 71_survey_dhw_allyears.py | HPC | Forecast DHW (members 0-24, leads 1-7) and observed DHW at every surveyed location × calendar month for all hindcast years 1986-2025 → `bleach_validation/survey_dhw_allyears.npz` (copy to data/bleach_validation/) |
| 72_random_year_significance.py `<spec> [t<N>] [staged]` | local | Random-year significance tests of the bleaching skill (user 2026-10-30), Jacox et al. 2022 spirit (same location, random years, years move together): default = random-year forecast DHW (B); `staged` = random-year OBSERVED DHW with the true model (exposure, `random_year_obs_significance.csv`) and with a random regional impact model per region (survey-weighted, `random_year_full_significance.csv`; uniform: `_full_uniform_`) |
| 73_climatology_permutation.py `<spec> [t<N>]` | local | Paired year-swap permutation test of ROC(forecast) − ROC(climatology) (test C; strict with few El Niño years) → `climatology_permutation.csv` |
| 74_benchmark_sources_table.py | local | Sources of the benchmark bleaching dataset (53's sample): sites, surveys, years, DHW and % bleached (range, mean), impact regions and a link per source → `tables/benchmark_sources_table.{tex,pdf,jpg}` |
| 75_skill_vs_climatology.py `<spec> [t<N>]` | local | MAIN bleaching significance (user 2026-11-01): skill vs the flat leave-one-year-out climatology (observed DHW of the other 39 years at the survey location x calendar month through the 1000 realisations of 47; `clim_loyo_survey.parquet`), paired year-swap permutation (filled = above the 95th percentile, one-sided; user 2026-11-01), year-bootstrap intervals: pooled ROC / BSS / SEDI P1 (50%) and P2 (regional k; climatology k tuned the same way) → `skill_vs_clim.csv`; timing = anomaly correlation of region-season mean % bleached, observed vs predicted on the same surveys (within-site anomalies, sites with >= 2 seasons, >= 10 surveys per region-season; season = Jul-Jun in the south), null = seasons permuted within region (LOYO climatology is anti-correlated with anomalies, so not the paired reference) → `timing_anomcorr.csv`, `timing_series.csv`; within-site SEDI (timing at individual sites: in each site the observed number of bleached seasons called yes from the top, vs zero, seasons permuted within region; drop-one-season range) → `within_site_sedi.csv`; site level = ROC over pairs within region-seasons and SEDI with the observed number of bleached surveys per region-season called yes from the top of the score (`metric` column) → `within_season_roc.csv` |
| 76_dhw_vs_climatology.py | HPC | DHW >= 4 counterpart of 75: cell-level ROC / BSS / SEDI (50% rule; `sedi_k`: k tuned per region and lead LOYO; `sedi_within`: within region-months) vs the LOYO calendar-month frequency; SEDI within cell-months over years vs zero (years permuted within region, 200) → `skill/dhw_within_site_sedi.csv`, paired year-swap test → `skill/dhw_vs_clim.csv` (copy to data/skill/); 4 CPUs, ~5 min |
| 77_plot_skill_vs_climatology.py `[spec]` | local | Skill at three aggregation levels vs climatology: a-c DHW, d-f pooled bleaching, g timing anomaly correlation (markers for pooled only), h-i within-season ROC, j-k within-season SEDI (no per-region markers), l within-site SEDI → `figs/hindcast_validation/<spec>/skill_vs_climatology.png`; 60 `sig=clim` uses 75/76 for Figure 1 |
| 55_bias_decomposition.py | local | Frequency bias of heat-driven bleaching >= 10% (observed DHW, LOYO) for coracle_v1 / v2_linear / v2_mixed by survey source and region → `tables/bias_decomposition.jpg` |
| 29_bleaching_case_studies.py → 30_plot_bleaching_case_studies.py | local | Bleaching case studies (all population surveys): ROC area, hit rate, FAR for >=10% bleaching, observed vs forecast DHW by lead |
| 48_obs_hotspot_monthly.py | HPC | Observed CoralTemp monthly-mean hotspot (SST − MMM) at all locations 1985–2024 (from 17's daily files) → `PIXEL_DIR/obs_hotspot_monthly_1985_2024.nc` (wrapper `run_48_obs_monthly.sh`) |
| 49_hindcast_sst_variability.py `<part>` | HPC | Hindcast SST interannual SD (single member, members 0–24, inits 1985–2023) per init month × lead → `PIXEL_DIR/hindcast_sst_var_part<k>.nc`; reads parquet in batches, 1 CPU / 1h15 (`run_49_variability.sh`; submit from a clean shell) |
| 50_east_africa_diagnostics.py [init] → 51_plot_east_africa_diagnostics.py | HPC → local | Why counterfactual exposure stays high in East Africa: CF hotspot = climatology (48) + forecast anomaly − attribution shift (slope × ΔGMT), per region/month, past El Niño anomalies, hindcast/obs SD ratio (49) → `OUT_DIR/ea_diagnostics/{monthly,pixels,sd}.csv` (copy to `data/ea_diagnostics/`) → `figs/Nino_forecast/east_africa_diagnostics.png`; after 48 and all 49 parts, 4 CPUs / 45 min |

`submission_scripts/run_forecast_sites.sh <init> [dGMT end year]` runs 05→06→08→09 at the sites.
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
  fitting sample (Coracle population surveys + gbr_external + panel_additions.R, targeted exclusions applied; column
  `dataset` = source, `region` = impact region); the v2 validation sample (26 v2, `data/bleach_validation/surveys_v2.csv`)
  is Coracle allpop + the same additions (24,938 surveys). Sources and rules: `data_sources_search.md`.
- Regions since 2026-10-30: forecast regions = impact regions (70). Earlier (kept as region_2026_10_29): MEOW-based (15); the Coral Triangle is split by MEOW ecoregion into
  `Coral_Triangle_S` "Southern Coral Triangle" (Sunda Shelf, Andaman, Java Transitional + Sulawesi/
  Makassar, Lesser Sunda, Banda Sea, Papua; high exposure) and `Coral_Triangle_NE` "Northern & Eastern
  Coral Triangle" (Philippines/N Borneo, Bismarck Sea, W Caroline Is.; low exposure). 19/20 read regions
  from `data/pixel_map.csv`, so regions can change without rerunning 05. Site products keep `Coral_Triangle`.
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
  k = bleaching where the fraction of realisations reaches the k tuned per impact region and lead on all hindcast years
  (41 allyears k; expected frequency; shading = range of the LOYO k; DHW uses the 50% rule in both). The old
  realisation-count time series (rule "realisations") is biased low for bleaching (pooled-member frequency bias 0.45-0.8)
  and is kept in the csv only. Bleaching thresholds 10% / 40% (40% only where the model reaches it); no-model regions
  (Red Sea & Arabia, SW Pacific & E Indo-Pacific, Tropical Eastern Pacific) have DHW and attribution only.
  Rerun 2026-10-30 after the additions review (driver `submission_scripts/run_v2_validation_forecast.sh`, ~30 min).
  Open (next week): global bleaching panel label shows all locations (denominators: locations with a model, 58,587 for
  10%, 40,745 for 40%; the 10% / 40% global lines are not nested); counterfactual bleaching in the k product where the
  counterfactual DHW is ~0 (low k); NW Pacific sigmoid (x0 = -2.6) gives bleaching at low DHW; empty bleaching panels of
  no-model regions; spatial cross-validation; captions.
  In the v2 combined maps (12 with spec) panels d and h show attributable peak DHW / bleaching as % of the forecast peak
  (user 2026-10-30; ratio of medians per 0.25° cell, grey where peak < 1 DHW / 2% bleaching); coracle_v1 maps keep absolute values.
  Bleaching levels use a zero-DHW baseline (state this in captions).
- Out of scope: validating forecast SST/DHW (colleague) and validating bleaching forecasts.
- Impact model aim (user): Coracle models PEAK bleaching. Post-peak follow-up surveys of an event (recovery /
  mortality rounds, where % bleached is low because the event ended while DHW is still high) are excluded from any
  data added to the panel (gbr_external: Keppel June/October 2020 rounds). In the Coracle panel only documented cases are
  excluded for the v2 baseline (65, `data_exclusions.txt`: Tanzania Jul-Nov 2024 mortality surveys, Madagascar 2016 surveys
  without a pale category); a general post-peak rule is a sensitivity test only (66). Surveys without prior heat are always kept.
  All surveys OUTSIDE the Coracle panel (user 2026-10-30): the general half-of-6-month-peak rule applies (additions_utils.py,
  `data_exclusions.txt` 2.5), so the survey DHW still measures the heat the corals experienced.

## Terminology and figures
- "Fraction of attributable forecast risk" (FAFR) = 1 − P_cf/P_f, computed where P_f ≥ 0.1 — a
  term we are coining; "Attributable peak bleaching"; "current warming" for the removed ΔGMT.
- All figures 183 mm wide (Nature double column), 7 pt text, 8 pt bold panel letters: use
  `figstyle.py` (`WIDTH`, `LETTER`, `apply()`). Maps follow Coracle: Equal Earth (central_longitude=180), light grey land, white ocean, cropped 40S–40N with an outline following the projection edge; combined forecast (left) | attribution (right) figure, 4 x 2 (maps_combined_*): peak month | exposure categories; peak DHW | attributable DHW (same scale); P(DHW>=4) | FAFR DHW>=8; peak bleaching | attributable bleaching (same scale).
- In-figure text is limited to axis, colourbar and legend labels and panel letters; explanations go
  in captions. Hollow markers on maps flag a caveat (observed carry-over / non-robust change).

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
- Case studies (29/30) kept as supplementary; "Other 2016" excluded (heterogeneous region).

