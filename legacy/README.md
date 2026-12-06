# legacy/

Scripts and drivers that are no longer part of the workflow (moved here 2026-12-02, with their git history). Kept for reference; they
are not maintained and may not run from this folder (they expect to run from the repository root). Their outputs, where kept, are in
`archive/` (local and HPC). Details of each are in the CLAUDE.md pipeline table and the git history.

## Forecasts at the survey sites (replaced by the forecast at all 74,338 reef locations: 05 pixels -> 19 / 20)

| Script | Was |
|---|---|
| 03_bootstrap_slopes.py | bootstrap warming slopes at the 4,473 survey sites (all locations: 18) |
| 06_attribution_metrics.py | per-site exposure and attribution metrics |
| 08_forecast_bleaching.py | bleaching forecasts at the sites |
| 11_map_data.py, 13_forecast_stats.py, 14_plot_FAFR_curves.py | site maps, summary table and FAFR curves |
| submission_scripts/run_forecast_sites.sh, run_03_bootstrap.sh | drivers of the above |

## First impact models (replaced by the Coracle attribution models: 109)

| Script | Was |
|---|---|
| 07_regional_impact_models.R, 37_loyo_impact_model.R | global linear `coracle_v1` model and regional variants, leave-one-year-out fits |
| 10_plot_impact_curves.py, 34_plot_regional_impact_SI.py | their impact curves and SI figure |
| 27_bleaching_r2.R, 31_bleaching_roc_pooled.py | early bleaching validation (R², ROC) |
| 53_impact_models_v2.R | province models on this project's own benchmark panel (`v2_mixed` until 2026-11-30) |
| 65_survey_exclusions.py, 66_postpeak_sensitivity.R | targeted survey exclusions and the post-peak sensitivity (now Coracle's rules) |
| 67_binned_linear_sigmoid.R, 68_plot_binned_linear_sigmoid.py | binned / linear / sigmoid comparison (Coracle's 3_impact_model/09 now) |
| 55_bias_decomposition.py, 64_plot_east_africa_madagascar.py | diagnostics of the earlier models |
| 36_bleaching_data_availability.py, 42_bleaching_survey_table.py | survey tables of the earlier sample |
| panel_additions.R, bleaching_additions/ | the survey additions pipeline (Coracle keeps its own copy in 2_bleaching_surveys/additions/); `bleaching_additions/data/additions_surveys.csv` is still read by 74 and the old modes of 26 |
| PLAN_aerial_baseline.md, PLAN_repeat_exposure.md | planning notes |

## Old drivers

| Driver | Was |
|---|---|
| run_provinces_rerun.sh | one-off rerun after the province change of 2026-11-06 |
| run_v2_validation_forecast.sh | static validation + forecast rerun of 2026-10-30 (now run_validation.sh / run_impact_model.sh) |
| run_skill_chain.sh | static hindcast verification counts (the leave-5-years-out version: run_l5yo.sh) |

## Validation scripts before 2026-12-06 (replaced by 76_dhw_skill, 75, 106, 78, 94, 98, 108 with the shared skilltests.py)

| Script | Was |
|---|---|
| 23_hindcast_counts.py, 24_skill_metrics.py, 59_anomcorr_shuffle.py | hindcast counts per ecoregion, regional metrics, anomaly correlation of the % of cells |
| 76_dhw_vs_climatology.py, 104_dhw_past_only.py | DHW skill of the leave-out and the past-only test (all reef-extent cells; also spatial skill) |
| 75_skill_vs_climatology.py, 106_bleaching_past_only.py | bleaching skill of the two tests (also spatial skill within seasons) |
| 78_plot_skill_scores_SI.py, 94_plot_skill_breakdown_SI.py, 96_plot_skill_by_initmonth.py, 108_plot_skill_overview_pastonly.py | previous SI skill figures and Figure 1 |
| 98_global_pct_recent.py | Figure 1a series after the hindcast period (% of cells) |
