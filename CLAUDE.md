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
| 23_hindcast_counts.py | HPC | Verification counts per year (provided forecast DHW vs obs) per ecoregion/lead, m25 + m51 |
| 24_skill_metrics.py | HPC | Skill metrics by region/ecoregion/stratum (El Niño windows +6 months): `global_pct_by_init.csv` (Figure 1a; % of cells with >= 50% of 25 members, moved from 32 on 2026-11-03), regional % series and anomaly correlations (59, Figure 1 `anomcorr` variant) |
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
| 59_anomcorr_shuffle.py | local | Year-shuffle significance (one-sided 95th percentile) of the regional anomaly correlation of % cells DHW >= 4 (Figure 1 `anomcorr` variant) → `data/skill/anomcorr_shuffle_significance.csv`; strata all / El Nino / non El Nino (non-El Niño added 2026-11-11 with its own generator) |
| 60_plot_skill_overview_v2.py `[spec] [anomcorr]` | local | **Figure 1** (layout user 2026-11-01/02): a time series of % cells DHW >= 4; DHW row b SEDI of the tuned rule (k per region and lead), c SEDI within cell-months (timing at individual cells; pooled + regions, tests vs zero), d spatial skill: SEDI within target months over all provinces (black) and within province-months (purple), all months (76); bleaching row e SEDI of the regional k, f SEDI within sites (pooled with test, provinces without markers; dashed = all-years climatology of the pool, ranks seasons only by survey month; c has none: zero by construction), g as d within seasons / province-seasons (75); y axes "Aggregate / Temporal / Spatial hindcast skill" (user 2026-11-03); filled = significant (b, d, e, g vs the flat LOYO climatology, dashed; c, f vs zero), one-sided 95th percentile → `figs/hindcast_validation/<spec>/skill_overview.png`; `anomcorr` (SI): c, f = anomaly correlations (59; 75 pooled) → `skill_overview_anomcorr.png`. `four` (trial, user 2026-11-04): four columns per row, anomaly correlation | aggregate SEDI | within-cell/-site SEDI | within-month/-season SEDI → `skill_overview_four.png`. Rerun driver: `submission_scripts/run_v2_validation_forecast.sh` (logs in `logs_v2/`) |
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
| 75_skill_vs_climatology.py `<spec> [t<N>]` | local | MAIN bleaching significance (user 2026-11-01): skill vs the flat leave-one-year-out climatology (observed DHW of the other 39 years at the survey location x calendar month through the 1000 realisations of 47; `clim_loyo_survey.parquet`), paired year-swap permutation (filled = above the 95th percentile, one-sided; user 2026-11-01), year-bootstrap intervals: pooled ROC / BSS / SEDI P1 (50%) and P2 (regional k; climatology k tuned the same way) → `skill_vs_clim.csv`; timing = anomaly correlation of region-season mean % bleached, observed vs predicted on the same surveys (within-site anomalies, sites with >= 2 seasons, >= 10 surveys per region-season; season = Jul-Jun in the south), null = seasons permuted within region (LOYO climatology is anti-correlated with anomalies, so not the paired reference) ; pooled also by stratum (user 2026-11-11: `El Nino` = province-seasons with most surveys in the El Niño windows, 28 of 95, 8 season-years; `non-El Nino`; same anomalies, permutations within province and stratum) → `timing_anomcorr.csv`, `timing_series.csv` (+ `el_frac`); within-site SEDI (timing at individual sites: in each site the observed number of bleached seasons called yes from the top, vs zero, seasons permuted within region; drop-one-season range) → `within_site_sedi.csv`; site level = ROC over pairs within province-seasons and SEDI with the observed number of bleached surveys per province-season (`sedi_within_season`) or per season over all provinces (`sedi_within_season_global`) called yes from the top of the score (`metric` column) → `within_season_roc.csv` |
| 76_dhw_vs_climatology.py `[nosite\|initmonth] [t8]` | HPC | DHW >= 4 counterpart of 75 (`t8`: DHW >= 8 from 57's counts8, outputs `_t8`, 4 CPUs ~10 min; user 2026-11-05 for 94's SI figure): cell-level ROC / BSS / SEDI (50% rule; `sedi_k`: k tuned per region and lead LOYO; `sedi_within`: within province-months; `sedi_within_month`: within target months over all provinces) vs the LOYO calendar-month frequency, paired year-swap test, plus H / F / false alarm ratio / bias of both rules (`*_P1`, `*_P2`) → `skill/dhw_vs_clim.csv`; SEDI within cell-months over years vs zero (years permuted within region, 200; skipped with `nosite`) → `skill/dhw_within_site_sedi.csv` (copy both to data/skill/); 4 CPUs, ~40 min (nosite ~5 min); `initmonth` (user 2026-11-09, for 96): the same scores per target calendar month (strata tm01-tm12, k tuned over all months), nothing else → `skill/dhw_vs_clim_tm.csv` (4 CPUs, ~5 min) |
| 77_plot_skill_vs_climatology.py `[spec]` | local | SI: skill at three aggregation levels vs climatology: a-c DHW ROC / SEDI / BSS, d-f pooled bleaching, g timing anomaly correlation (markers for pooled only), h-i within-season ROC, j-k within-season SEDI (no per-region markers), l within-site SEDI → `figs/hindcast_validation/<spec>/skill_vs_climatology.png` |
| 78_plot_skill_scores_SI.py `[spec] [t<N>]` | local | SI (user 2026-11-01): all skill scores of the 50% and tuned-k rules vs the flat LOYO climatology, rows all / El Niño / non-El Niño, columns ROC area, SEDI, H, F, false alarm ratio, frequency bias (markers on ROC and SEDI only); DHW (76) and bleaching (75) → `figs/hindcast_validation/<spec>/[t<N>/]skill_scores_{dhw,bleaching}.png`, `tables/skill_scores_*_<spec>[_t<N>].{tex,pdf,jpg}` |
| 80_baseline_adjusted_skill.py `[spec]` | local | EXPLORATORY (user 2026-11-03, new files only): skill of the heat-driven bleaching forecast against baseline-adjusted bleaching (observed minus the zero-DHW baseline of the leave-one-year-out province model: site (or ecoregion-mean site) + ecoregion x month + mean year fixed effects + f(0); >= 10%) vs total bleaching on the same surveys: frequency-matched SEDI aggregate / within season / within province-season / within site, ROC, call allocation across provinces → `model_outputs/<spec>/baseline_adjusted_*.csv`, `tables/baseline_adjusted_skill_<spec>.{tex,pdf,jpg}` |
| 82_swap_independence.py `[spec]` | local | EXPLORATORY (user 2026-11-04): can the swap test of the aggregate SEDI (Figure 1 b, e) use smaller blocks than years? Exact per year x province swap effects, pairwise correlations across provinces (sign-flip p), and the test with blocks = years / basins (Atlantic \| Indian \| Pacific; \| GBR split) / province-years. Result: Tropical Atlantic ~independent, Indo-Pacific provinces correlated through 2016/17, significance barely changes (bleaching lead 4 p 0.10 → 0.06); kept year blocks, smaller blocks noted as an option. Needs 76 `unitsonly` (`skill/dhw_unit_counts.npz` → data/skill/) → `model_outputs/<spec>/swap_independence_*.csv` |
| 81_climatology_dhw_correlation.py `[spec]` | local | SI table (user 2026-11-03): Spearman correlation across surveyed cells, within province-months, between the climatology and that month's observed DHW (median 0.65): heat stress recurs where sites have warmed more since the ~1988 MMM baseline or are more variable, so the climatology knows much of WHICH reefs bleach within a province → `tables/climatology_dhw_correlation_<spec>.{tex,pdf,jpg}` |
| 83_forecast_exposure_table.py `[init] [spec]` | local | Table (user 2026-11-04): % of forecast locations reaching DHW >= 4 / 8 and heat-driven bleaching >= 10 / 30% at any time in the stats window (lead months 2-7), forecast vs counterfactual, per coral reef province and global, tuned-k and 50% products (19's pixel_metrics) → `tables/forecast_exposure_<init>_<spec>.{tex,pdf,jpg}`; row 'All reef locations' (user 2026-11-09) beneath Global: the same exposed locations as % of all 74,338 reef locations (provinces without a forecast and CoralTemp-gap locations count as not exposed; csv product `<k|p50>_all`), and 'not forecast' rows with the location counts of Tropical Eastern Pacific, Red Sea & Arabia, Central Pacific |
| 84_skill_overview_table.py `[spec]` | local | Tables (user 2026-11-04) of the globally pooled numbers of Figure 1 (60 incl. the `four` anomaly-correlation column), DHW and bleaching separately: score by lead, * = significant (figure's test), climatology column → `tables/skill_overview_{dhw,bleaching}_<spec>.{tex,pdf,jpg}` |
| 85_plot_forecast_evolution.py `[spec] [rule=k\|p50] [high]` | local | EXPLORATORY (user 2026-11-04): forecast evolution over the 2026/27 El Niño: every initialisation from May 2026 overlaid on one May 2026 - April 2027 axis (19's regional time series; forecast solid, counterfactual dashed, colour = initialisation month, dot = first month), DHW >= 4 \| bleaching >= 10% (`high`: 8 / 30%), global + provinces → `figs/Nino_forecast/<spec>/forecast_evolution_<rule>[_high].png` |
| 86_province_mapping_table.py | local | Table (user 2026-11-05): coral reef provinces (63) ↔ MEOW realms / provinces, ecoregions, forecast locations, benchmark surveys (all / DHW >= 4), model form, in forecast; cross-realm members listed in the caption (Andaman, Eastern Indo-Pacific realm, subtropical margins) → `tables/province_mapping.{tex,pdf,jpg}` |
| 87_fe_skill_variants.py `[spec]` | local | Robustness of the bleaching validation to the FE treatment (user 2026-11-05), top row of 78 per variant: (a) heat-driven forecast vs total observed bleaching, (b, main = 75) heat-driven vs observed heat-driven (full-fit baseline removed), (c) heat-driven + zero-DHW baseline of the LOYO fit (80 `B_site`, added to every realisation; climatology likewise) vs total observed; k tuned per variant as 41; year-swap test as 75 → `model_outputs/<spec>/fe_variants_skill.csv`, `figs/hindcast_validation/<spec>/skill_scores_fe_variants.png`, `tables/fe_variants_skill_<spec>.{tex,pdf,jpg}` |
| 88_obs_nino_dhw.py `[years]` → 89_plot_nino_comparison.py `[spec] [rule=k\|p50] [high] [years=2015,2023]` | HPC → local | Observed monthly DHW (22) at all forecast locations for May-April windows of past El Niños and 2026 so far (`obs_dhw_nino_windows.parquet` → data/); 89 (user 2026-11-05): 85's forecasts of all inits (no counterfactual) with the observed % of locations DHW >= 4 and observed-DHW bleaching >= 10% (impact.py full fit, 19's draws, lead-0 k of 41 allyears) of 2015/16, 2023/24 and 2026 so far (2024/25 dropped: not a build-up; forecasts all one red, observed dashed) → `figs/Nino_forecast/<spec>/nino_comparison_<rule>[_high].png` |
| 90_hindcast_event_series.py `<onset year> [spec]` → 91_plot_hindcast_events.py `<year> [spec] [rule=k\|p50] [high]` | HPC → local | Past El Niños in hindcasts and observations (user 2026-11-05): 90 = for every init from May of the onset year to the end of the verification window (2015: 2015-05..2016-11, 2023: 2023-05..2024-10) and lead 1-7, % of forecast-province locations with DHW >= 4 / 8 and heat-driven bleaching >= 10 / 30% under 19's rules (k: 79 / 41 allyears; p50), members 0-24, full-fit impact models, rng 42 draws; plus observed per target month (lead-0 k) → `hindcast_event_<year>_<spec>.csv` (copy to data/; 8 CPUs, ~12 min); 91 = 89-style figure per event (hindcasts red, observed dashed) → `figs/hindcast_validation/<spec>/hindcast_event_<year>_<rule>[_high].png`; `dhw` / `bleaching` modes (user 2026-11-05, candidate main figure): one variable, columns 2015/16 | 2023/24 | 2026/27 (forecast inits May-Oct 2026 from 19, 51 members; observed so far from 89's `obs_nino_region_timeseries_<spec>_<rule>[_high].csv`, so run 89 for the rule first; axis May 2026 - Nov 2027 = same length as 2015/16), all observed black dashed, y ticks only in the left column, one y label on the second row → `hindcast_events_<dhw|bleaching>_<rule>[_high].png`. Caveat: the k product at 30% with observed DHW uses the lead-0 k (NW Pacific 0.07 vs 0.28-0.40 at leads 2-7, tuned at 10%), inflating observed NW Pacific severe bleaching (2023/24 peak 95% k vs 27% p50); p50 compares like with like |
| 92_plot_maps_simple.py `[tag] [spec]` | local | Simplified 2 x 2 forecast maps (user 2026-11-05), DHW left \| bleaching right: a peak DHW (19 peak_DHW = peak over leads 1-7 of the member-median DHW), b peak heat-driven bleaching (impact model of that peak, central parameters), c P(DHW >= 4) over members, d P(bleaching >= 30%) over the 1000 realisations (c, d: stats window leads 2-7); 0.25 deg medians, colours of 12 (OrRd, RdPu, Blues) → `figs/Nino_forecast/<spec>/maps_simple_pixels_<tag>.png`; map centred on 160E (Africa whole) with dark grey dots at reefs without a forecast (Red Sea & Arabia, Central Pacific, Tropical Eastern Pacific) via `mapstyle.py` (user 2026-11-13, shared with 93) |
| 93_plot_attribution_overview.py `[tag] [spec]` | local | Attribution overview (user 2026-11-05), one figure: a map of FAFR for heat-driven bleaching >= 30% (19 FAFR_Bleaching30 over the 1000 realisations, leads 2-7; grey where P_f < 0.1; 0.25 deg medians, Reds as 12), b global exceedance curves of peak bleaching, forecast vs counterfactual (20; 21's exceedance_panel), c FAFR curves for bleaching >= 10 / 30% over the locations at risk = P_f >= 0.1 (the set coloured in a; user 2026-11-05: fixed share, independent of the k / p50 products, which only select locations and shift the curve because FAFR is higher where P_f is low), marks at FAFR 0.5 and 0.8 ("vast majority", dashed; 2026-10: 69% / 79% of 51,258 / 43,185 locations) → `figs/Nino_forecast/<spec>/attribution_overview_<tag>.png`; `ts` (trial, user 2026-11-13): extra top row a-c = forecast (red) vs counterfactual (black) % of locations with bleaching >= 30% of the latest init for the Western Indian Ocean, Coral Triangle, GBR: solid nested k, dashed 50% rule, shading 5-95% over realisations (19 `realisations`, as e's bands) → `_ts.png` |
| 94_plot_skill_figures.py `[spec]` | local | Final skill figures (user 2026-11-05, simplifying 60's `four`): main `skill_overview_main.png` = a global % of cells with DHW >= 4 (observed vs every init; since 2026-11-11 extended to LATEST_INIT with 98, grey = 2026/27 forecast period) and one row: b DHW >= 4 anomaly correlation (59; Global by stratum all / El Niño / non-El Niño since 2026-11-11, was Global + provinces), c DHW >= 4 aggregate SEDI (76 sedi_k), d bleaching anomaly correlation (75 pooled; + El Niño / non-El Niño province-seasons without markers: 8 El Niño season-years, not calibratable), e bleaching >= 30% aggregate SEDI, nested k (75 t30 P3; user 2026-11-05: significant at every lead, 10% in the SI); SI `skill_breakdown_SI.png` = aggregate SEDI (DHW 4 / 8 tuned k, bleaching 10% tuned k, 30% nested k), temporal (within-cell / within-site SEDI, pooled + provinces) and spatial skill (within month / province-month, within season / province-season) for DHW >= 4, DHW >= 8 (76 t8), bleaching >= 10% and >= 30% (75 t30); frequency-matched scores, no k (DHW: member fraction, bleaching: mean predicted bleaching); tests and styles as 60 → `figs/hindcast_validation/<spec>/` |
| 95_plot_attribution_timeseries.py `[dhw\|bleaching] [spec] [rule=k\|p50\|kn] [high]` | local | SI attribution time series (user 2026-11-05): the 2026/27 column of 91's `hindcast_events_*` (global + coral reef provinces), every init May-Oct 2026 forecast (red) and counterfactual (blue; 19's fact / cf of the same rule), observed so far black dashed (89's file), axis May 2026 to the last forecast month; default bleaching rule=kn → `figs/Nino_forecast/<spec>/attribution_timeseries_<dhw\|bleaching>_<rule>[_high].png` |
| 96_plot_skill_by_initmonth.py | local | SI variant of 78's `skill_scores_dhw.png` by calendar initialisation month (user 2026-11-09): rows lead months 1, 4, 7, x = init month (target month = init + lead - 1), columns ROC / SEDI / H / F / FAR / bias of the 50% and tuned-k rules vs the LOYO climatology of that month (dashed), filled = significant (year-swap) → `figs/hindcast_validation/v2_mixed/skill_scores_dhw_initmonth.png`, `tables/skill_scores_dhw_initmonth.{tex,pdf,jpg}`; input 76 `initmonth` (`data/skill/dhw_vs_clim_tm.csv`). Lead 1 is near perfect (DHW of the init month is mostly observed heat) |
| 97_plot_nino_forecast_main.py `[bleaching\|dhw] [spec] [rule=kn\|k\|p50] [high]` | local | MAIN forecast figure of the 2026/27 El Niño (user 2026-11-10; validation shown elsewhere): 3 x 2 equal panels (Global + 5 forecast provinces), % of locations with heat-driven bleaching >= 10% (30%; dhw: DHW >= 4 / 8), every init since May 2026 solid red (19, factual), observed dashed: 2015/16 green and 2023/24 blue shifted onto the 2026/27 calendar (90's observed series), 2026 so far black (89's file; run 89 for the rule first); default rule kn `uncertainty` (user 2026-11-11): band (alpha 0.1) for the latest init = 5-95% over realisations (19 rule `realisations`), re-centred on the rule's value because the realisation series is biased low for bleaching; `uncertainty=raw` as is, `uncertainty=rules` (user 2026-11-11) between the rule and the 50% rule (`_unc` / `_uncraw` / `_uncrules`) → `figs/Nino_forecast/<spec>/nino_forecast_<bleaching\|dhw>_<rule>[_high][_unc\|_uncraw].png`; `paper` (user 2026-11-13, **Figure 2** = `bleaching high paper`, styled after `figs/bleaching_forecast_redesign.pdf`): all inits solid red, 50% rule of the latest init dashed red (lower bound), observed lines solid, month-only ticks, no letters / n / notes, legend centred below → `_paper.{png,pdf}` |
| 98_global_pct_recent.py `[start year]` | HPC | Figure 1a series beyond the hindcast period (user 2026-11-11): global % of forecast-province cells with >= 13 of members 0-24 at DHW >= 4 / 8 and observed %, every init from 2025 to LATEST_INIT incl. unobserved targets, from 57's cell counts (rerun 57 for the current year) and 22 → `skill/global_pct_recent.csv` (copy to data/skill/; identical to 24 where both exist; read by 94) |
| 99_obs_cf_2026.py `[spec]` | HPC | Observed and counterfactual observed 2026 extent (user 2026-11-14, for 100): daily CoralTemp hotspots (04 store) minus slope x dGMT for the 100 bootstrap slope samples (as 05), monthly max DHW from May 2026, bleaching via impact.py (1000 draws, rng 42), rules k / kn / p50 with the lead-0 k (as 89; factual rows reproduce 89 exactly) → `obs_cf_2026_<spec>.csv` (copy to data/; 8 CPUs ~5 min). Counterfactual observed bleaching >= 30% ~0% in Aug-Oct 2026 in WIO, CT, GBR |
| 100_plot_press_figure.py `[tag] [spec]` | local | Press-release figure (user 2026-11-14, layout after Climate Impact Lab El Nino report Fig. 2): Equal Earth map clipped to 20W-165E, 36S-26N with curved sides, Coracle background (stock image ocean, dark grey land), province outlines (smoothed envelope of all reef locations: 2 deg buffer, 6 deg closing; Coral Triangle minus its neighbours so outlines meet; user 2026-11-14) with leader lines to the nearest outline point; West Africa - GBR (Atlantic and NW Pacific cut) of P(bleaching >= 30%) in lead months 2-7 (OrRd) for WIO, CT, GBR, other reefs grey; three pop-out panels with leader lines: observed Aug-Oct (black) and counterfactual observed (blue; 99), forecast of the latest init kn solid / p50 dashed, red factual, blue counterfactual, bridged from the last observed month in the forecast colour; header "Up to X% of reefs (Y% without warming)" from the kn peaks → `figs/Nino_forecast/<spec>/press_figure_<tag>.{png,pdf}` |
| 101_past_only_fits.R → 101_past_only_validation.py | local | EXPLORATORY "no future data" bleaching validation (user 2026-11-14, as Andreas's past-only bias adjustment): linear province models (v2_linear form, user: sigmoids not identifiable pre-event) fitted on benchmark surveys before 2015 / 2023 (`model_outputs/past_<cutoff>/`, impact.py accepts `past_*` specs; pre-2015 DHW >= 8: GBR 1, CT 1, WIO 0 surveys; slopes 4.4 / 6.4 / 3.2 / 5.8 / 4.6 vs full 3.8 / 6.4 / 3.0 / 3.8 / 4.7), k tuned on pre-cutoff surveys, past-only climatology (pre-cutoff years); scored on 2015-16 (five provinces, 3,877 surveys) and 2023-24 (Tropical Atlantic only: no GBR / NW Pacific surveys in the panel, CT / WIO ~50) vs LOYO v2_linear and v2_mixed (main) with their LOYO climatologies; ROC / SEDI / H / F / FAR / bias, tuned rule (nested at 30%), no tests → `model_outputs/past_only/scores.csv`, `figs/hindcast_validation/v2_mixed/past_only_skill.png`, `tables/past_only_skill.{tex,pdf,jpg}`. Result: 2015/16 past-only ~ LOYO (pooled SEDI lead 1 / 4 / 7 at 10%: 0.58 / 0.50 / 0.51 vs main 0.59 / 0.56 / 0.56; 30%: 0.77 / 0.60 / 0.59 vs 0.75 / 0.61 / 0.54; bias slightly higher, up to 1.4 at 30%); 2023/24 Caribbean: all models identical (Caribbean linear anyway) and saturated (bias ~1.8, F ~1 at 10%; ROC falls to < 0.5 by lead 5: a DHW-forecast limitation, not the impact model). Figure and table show 2015/16 only (user 2026-11-14: all provinces, most data; 2024 Caribbean likely post-mortality surveys after 2023 that the half-of-6-month rule cannot catch, peaks ~8+ months apart); scores.csv also has 2023 and 2024 separately (same pre-2023 fit): within each season ROC stable over leads (2023 0.78-0.85, 2024 0.56-0.66, both ~ the climatology), so the pooled collapse is between seasons (2023 intensity underestimated at leads >= 4, mean predicted 58 -> 24%, 2024 over-forecast); yes/no saturated (2023: 285 of 299 bleached; 2024: everything called yes, 43 events, bias ~7; 2023 >= 30% hit rate 0.41 at lead 7) |
| 102_past_only_by_year.py | local | EXPLORATORY (user 2026-11-15): past-only skill by test year 2010-2023 (101's fits for every cutoff 2010-2023): fit and k on years < Y, past-only climatology, scored on year Y pooled over the five provinces, bleaching >= 30% nested k, vs LOYO v2_mixed on the same surveys; years with < 30 events (2011, 2012, 2013, 2018, 2019, 2021, 2022) dropped from the figure (user 2026-11-15; listed in the table); row labels / table columns give the training data (fitting-sample surveys before Y, at DHW >= 4, >= 30% bleached) and test data (surveys, events) → `model_outputs/past_only/scores_by_year.csv`, `slopes_by_cutoff.csv`, `figs/hindcast_validation/v2_mixed/past_only_skill_by_year.png` (one row per year), `tables/past_only_skill_by_year.{tex,pdf,jpg}`. `p50` (user 2026-11-15): 50% rule instead of the nested k (no tuning; suffix `_p50`): under-calls in the broad windows (bias 0.1-0.4 from lead 2) but over-calls 2022-24 too (bias 1.2-1.7 at leads 0-5), so the 2023/24 over-prediction is not specific to the k rule. `after` (user 2026-11-15; MAIN SI figure of the past-only validation, user decision: closest to the main overall spatio-temporal skill; single-year and 2015/16 (101) versions supporting): test on all surveys from Y to 2024 (expanding, overlapping windows), Y = 2010, 2012, ..., 2022 → `_after` outputs; past-only ~ main for every start year (SEDI leads 4-7 ~0.45-0.55 for start years 2010-2016 with 7-13k training surveys; rows from 2018 include the saturated 2023/24 Caribbean, bias ~1.7-2). H and F both rise for later start years because the test surveys are increasingly hot (DHW >= 4: 27% of surveys from 2010 -> 76% from 2022; 2023/24 share 5% -> 73%) while fewer hot surveys show heat-driven bleaching >= 30% (56-60% -> 43-48%): non-events at DHW >= 4 make up 15% -> 65% of all non-events (repeat exposure / post-mortality, e.g. GBR 2017, Caribbean 2024). Result (single years): only 2010 fails (pre-2010 Coral Triangle slope -1.0 from 9 surveys at DHW >= 4; CT holds 25 of 45 events; ROC 0.35); 2014-2023 past-only ~ LOYO (2014 / 2015 past-only SEDI higher: LOYO k under-calls, bias 0.1-0.4) |
| 55_bias_decomposition.py | local | Frequency bias of heat-driven bleaching >= 10% (observed DHW, LOYO) for coracle_v1 / v2_linear / v2_mixed by survey source and region → `tables/bias_decomposition.jpg` |
| 48_obs_hotspot_monthly.py | HPC | Observed CoralTemp monthly-mean hotspot (SST − MMM) at all locations 1985–2024 (from 17's daily files) → `PIXEL_DIR/obs_hotspot_monthly_1985_2024.nc` (wrapper `run_48_obs_monthly.sh`) |
| 49_hindcast_sst_variability.py `<part>` | HPC | Hindcast SST interannual SD (single member, members 0–24, inits 1985–2023) per init month × lead → `PIXEL_DIR/hindcast_sst_var_part<k>.nc`; reads parquet in batches, 1 CPU / 1h15 (`run_49_variability.sh`; submit from a clean shell) |
| 50_east_africa_diagnostics.py [init] → 51_plot_east_africa_diagnostics.py | HPC → local | Why counterfactual exposure stays high in East Africa (= Western Indian Ocean coral reef province; forecast provinces only, labels as Figure 1, since 2026-11-04): CF hotspot = climatology (48) + forecast anomaly − attribution shift (slope × ΔGMT), per region/month, past El Niño anomalies, hindcast/obs SD ratio (49) → `OUT_DIR/ea_diagnostics/{monthly,pixels,sd}.csv` (copy to `data/ea_diagnostics/`) → `figs/Nino_forecast/east_africa_diagnostics.png`; after 48 and all 49 parts, 4 CPUs / 45 min |

`submission_scripts/run_forecast_sites.sh <init> [dGMT end year]` runs 05→06→08→09 at the sites.
New initialization (2026-11 onwards): download the daily CoralTemp hotspots on the internet login node
(`ssh bsc400019@n4login0.bsc.es`, curl from NOAA STAR into `CORALTEMP_DAILY_DIR`), set `coracle_utils.LATEST_INIT` (defaults of
83/92/93, `NINO_INITS` of 85/89/91/95), push, then `submission_scripts/run_new_init.sh <init>` (HPC 04 → 05 pixels + sites, 22 →
19/20/61/88, then local figures and tables; hindcast validation unchanged).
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
  Numbers for the text: tables 83 (forecast exposure) and 84 (Figure 1 pooled skill).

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
- Significance markers only where the test can be calibrated (memory): no markers for per-region bleaching timing or
  within-season scores (a few seasons hold most events).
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

