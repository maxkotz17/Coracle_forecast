# GBR bleaching observations from external sources (exploratory)

The Great Barrier Reef is poorly covered in the Coracle bleaching panel: 383 Population-level surveys at 94 sites,
2003-2017, all of them GCBD Reef Check records. This folder collects openly available GBR bleaching observations
(AIMS, JCU, GBRMPA, the published literature), puts them on one schema and checks how far they overlap with the
Coracle data. Nothing here changes the main pipeline.

## Run order (from inside `gbr_external/`)

| Script | What it does |
|---|---|
| `01_download.py [--force]` | Downloads every openly accessible file from its persistent URL into `data/raw/<source>/` and skips files already there. Zip files are extracted. The URL, landing page or DOI, first access date, size and SHA-256 of each file go into `data/raw/download_log.csv`, and on later runs the stored checksums are checked. |
| `02_harmonise.py` | Parses each source into `data/gbr_bleaching_harmonised.csv`, one row per survey observation, and writes the provenance table `data/sources.csv`. That table includes the restricted and request-only sources, which are not downloaded. |
| `03_overlap_coracle.py` | Adds overlap flags against the Coracle data and the full GCBD to the harmonised table, and writes `data/gbr_overlap_summary.csv` (per source, sub-source and year), `data/gbr_overlap_summary_by_source.csv`, `data/gbr_overlap_pairs.csv` (same-year pairs within 5 km with both values) and `data/coracle_gbr_counts.csv`. It reads the Coracle panel from `/home/mkotz/Documents/projects/Coracle/bleaching_data_final/`. |
| `04_coracle_additions.py` | Selects new surveys for the Coracle panel at sites with repeat surveys of the same type (transect; RHIS), sites = 0.5 km single-linkage clusters per type, >= 2 surveys. Excludes the GCBE3 Thompson rows (% of benthic points), AIMS rows with inconsistent classes, duplicates and rows already in Coracle. Ecoregion = MEOW of the nearest forecast location mapped to Coracle's names; nearest forecast location (`coord_id`) for DHW → `data/coracle_additions_surveys.csv`. |
| `05_extract_obs_dhw.py [additions\|all]` | **HPC**: observed CoralTemp monthly max DHW at `coord_id` in the survey month (and lags -6..5), as for the validation surveys (matches the panel `dhw`: r = 0.999). Copy the 04 output to the HPC `gbr_external/data/` first and `data/coracle_additions_dhw.csv` back. |
| `06_impact_models_additions.R` | Global and regional impact models as `../07_regional_impact_models.R` for the Coracle panel (`coracle`, reproduces 07), `+ transect` and `+ transect and RHIS` → `data/model_outputs/<variant>/`, `data/model_outputs/summary.csv`. Conley 200 km SEs; 100 km where 200 km is not positive definite (GBR with RHIS). |
| `07_plot_impact_curves.py <variant>` | Version of `figs/impact_curves_regional.png` per variant, Coracle-only estimates dotted → `figs/impact_curves_regional_<variant>.png`. |
| `08_summary_tables.py` | LaTeX → PDF/JPG summary tables: `tables/table_gbr_sources` (Coracle panel and every new source by measurement type: years, observations, sites, observations at new sites, ≥ 10% bleached, DHW median/range/% ≥ 4; needs `05_extract_obs_dhw.py all` on the HPC) and `tables/table_gbr_panel` (surveys in the 06 refits by model region, GBR regional slopes). |
| `09_record_checksums.py` | SHA-256 of the derived data files (incl. the HPC DHW outputs) → `checksums.sha256` (tracked). |
| `10_build_coracle_csv.py` | Coracle extravars CSV + new GBR surveys (core columns and DHW) → `data/Coracle_extravars_plus_GBR_transect_RHIS[_aerial].csv`. |
| `11_plot_impact_curves_steps.py` | Impact curves showing each data addition (Coracle dotted, + transects and RHIS dashed, + aerial solid) → `figs/impact_curves_regional_steps.png`. |
| `12_table_gbr_steps.py` | GBR observations, sites, years, DHW median/range at each step → `tables/table_gbr_steps.{tex,pdf,jpg}`. |
| `13_aerial_footprint.py` | Plan Stage 1b: aerial reefs matched to GBRMPA/TS reef outlines; area, max dimension, CoralTemp cells per reef → `data/aerial_footprint[_cells].csv`. |
| `14_aerial_dhw_spread.py` | HPC: observed DHW at every cell of each aerial reef in the survey month (range, area-weighted mean vs DHW used) → `data/aerial_dhw_spread.csv`. |
| `15_aerial_vs_inwater.py` | Plan Stage 1c: aerial scores vs in-water surveys on the same reef / within 5 km → `data/aerial_inwater_pairs.csv`, `figs/aerial_vs_inwater.png`. |
| `16_tables_aerial_diagnostics.py` | LaTeX/JPG tables of 13-15 → `tables/table_aerial_footprint.jpg`, `tables/table_aerial_vs_inwater.jpg`. |
| `17_plot_aerial_vs_inwater_scatter.py` | In-water vs aerial % per aerial score with the 1:1 line and category bands → `figs/aerial_vs_inwater_scatter.png`. |
| `18_latitude_interaction.R` | Plan Stage 2a: DHW x abs_lat in global samples (with/without GBR, region-balanced, leave-one-region-out), regions, ecoregions, aerial sensitivities → `data/model_outputs/latitude_interaction.csv`. |
| `19_plot_latitude_interaction.py` | Forest plot and table of 18 → `figs/latitude_interaction.png`, `tables/table_latitude_interaction.jpg`. |
| `20_binned_models.R` | Plan Stage 2b: binned FE models (Coracle 08 style; fine bins for global/GBR, coarse elsewhere; `fine` = fine everywhere) per region, plus linear fits on the same surveys → `data/model_outputs/binned_{models,linear}.csv`. |
| `21_plot_binned_models.py` | Figure and table of 20 → `figs/binned_models.png`, `tables/table_binned_models.jpg`. |
| `22_thermal_history.py` | HPC: DHW SD and hotspot SD 1985-2004 (Coracle 08 recipe) at forecast locations of the new and Coracle sites (reproduces Coracle's values exactly) → `data/thermal_history.csv`. |
| `23_thermal_interaction.R` | DHW x z with z = standardised abs_lat / DHW SD / hotspot SD, global and per region → `data/model_outputs/thermal_interaction.csv`. |
| `24_plot_thermal_interaction.py` | Forest plot and table of 23 → `figs/thermal_interaction.png`, `tables/table_thermal_interaction.jpg`. |
| `25_sigmoid_models.R` | Sigmoid DHW response with FE (fixest feNmlm), global and GBR (new baseline), vs linear (dBIC) → `data/model_outputs/sigmoid_fits.csv`, `sigmoid_vcov_<sample>.csv`; curves drawn in 21. |
| `26_table_sigmoid.py` | Table of 25 → `tables/table_sigmoid.jpg`. |

Python: pandas, numpy, scipy, geopandas (shapefiles), openpyxl and requests; versions used in `requirements.txt` (pandas
>= 2.2 is needed). R 4.1.2 with fixest 0.14.2 and dplyr 1.2.1 for 06. `09_record_checksums.py` writes the SHA-256 of
the derived data files (including the HPC-produced DHW files) to the tracked `checksums.sha256`; check a rerun with
`sha256sum -c checksums.sha256` from inside `gbr_external/`.

## Decisions for the panel additions (04-06; agreed with the user after an external review)
- **Overlap with Coracle**: only literal copies of Coracle records are excluded (`likely_in_coracle`: same year-month,
  within 5 km, identical %). Other surveys near Coracle sites, including same-year surveys within 5 km (about a fifth of
  the additions), are genuinely separate observations and are kept; spatial dependence is handled by the standard
  errors, not by exclusion.
- **Same reef-month surveyed by two programmes** (e.g. an AIMS transect and an Eye on the Reef RHIS) falls in two
  sites, because sites are built per survey type: kept, not flagged (independent teams, methods and patches).
- **Peak bleaching only**: documented post-peak follow-up surveys (`post_peak`: Keppel June / October 2020) are
  excluded, as Coracle models peak bleaching. Since 2026-10-30 (review of the external additions) the general rule of
  `../additions_utils.py` also applies (05 additions: `post_peak` / `keep` in `data/coracle_additions_dhw.csv`): a
  site-month is post-peak if the maximum DHW of the previous 6 months reached >= 4 and its DHW is below half of it;
  sites keep >= 2 such site-months. Read by 53, 67 and 26 v2.
- **% of live colonies**: where colony / point counts are given (AIMS, Frade, EcoRRAP), recently dead colonies are
  excluded from the denominator, consistent with Reef Check (% of the coral population bleached) and RHIS (% of
  living coral bleached).
- **AIMS 2017 in-water**: the 32 of 40 rows whose bleaching classes do not sum to 100 are dropped (the 2017 layer is
  internally inconsistent; its BLEACH_PER also correlates only 0.34 with 100 - CAT.1). Worth querying with AIMS.
- **RHIS visual estimates** are kept in the pooled variant: random error in the outcome does not bias the OLS slope
  (it widens the uncertainty; attenuation comes from error in DHW), and the RHIS values are site means over several
  plots. Systematic differences (pale colonies counted as bleached) remain a caveat.
- **Sites = location x programme x depth band** (0.5 km clusters; <= 6 m vs deeper; RHIS = one programme), the same
  rule for transect and RHIS, so only true repeats of a fixed spot, depth zone and method inform the site fixed
  effect (without the split, transect depth correlated 0.34 with DHW within sites; with it 0.07, RHIS -0.02).
- **One observation per site-month**: surveys of the same site in the same year-month (separate spots, habitats or
  depths, often the same day; they share DHW and all fixed effects) are averaged, as in the Coracle panel. This
  removes most former transect "repeats" (they were replicate habitats/depths in one month).
- **Aerial reef scores (exploratory third survey type, 04)**: category -> % with the Eakin et al. 2026 mid-points;
  treated as independent observations (only literal copies of Coracle records dropped; none); site = normalised GBRMPA
  reef ID (new Site_IDs from 950000) even where positions differ between years; one observation per reef-month; reefs
  with >= 2 site-months; 1998 scores without a month assigned March. 2020 included (`INCLUDE_AERIAL_2020`): the data package has classes 0-5
  (AIMS 6-class scale: 4 = 61-90%, 5 = >90%; mid-points 75.5 / 95, `AERIAL_2020_MID`; user decision 2026-10-29,
  previously both 80.5). 6 far-northern reefs nearest a Torres Strait-adjacent MEOW ecoregion count as Central and northern GBR.
  Variant `plus_transect_rhis_aerial` in 06/07.
- **Coracle-format CSVs (10)**: `data/Coracle_extravars_plus_GBR_transect_RHIS[_aerial].csv` = Coracle's
  `Final_Combined_Data_all_levels_01July2026_extravars.csv` plus the additions (core columns and DHW only; Source
  GBR_transect / GBR_RHIS / GBR_aerial; Bleaching_Level Population).
- **Baseline (user decision)**: Coracle's `_extravars` file (Population-level surveys incl. single-survey sites; =
  all-levels Population rows + MERMAID), not the panel file used by `../07`; fit uses 8,308 vs 6,897 surveys (944
  non-singleton surveys are not in the panel), global DHW 3.89 vs 3.82. The all-levels file's extra rows are colony-level
  and unlabelled records (incl. the Donner 1998/2002 aerial scores), not used.
- **Standard errors**: Conley 200 km for the global and regional models; the GBR regional model is clustered by survey
  year in every variant (Conley is not positive definite for the GBR fits with the new data at 200-500 km, and the
  region has only 2 Coracle ecoregions).

## Data types (`data_type`)
- **transect**: in-water quantitative survey along transects, quadrats or plots, giving the % of colonies, or of
  hard-coral points or cover, that are bleached at a site. This includes belt transects, photo-transects,
  point-intercept and photogrammetry plots, and it is the type comparable to GCBD `Percent_Bleached` at Population
  level. Where `method_detail` says "inferred", the method is not stated in the source.
- **aerial**: reef-level visual score from aircraft at about 150 m, on categories 0-4 (<1, 1-10, 10-30, 30-60
  and >60% of coral bleached). The 2020 survey uses the AIMS 6-class scale (0 none, 1-10, 11-30, 31-60, 61-90, >90%; Cantin et al. 2024 report).
- **manta_tow**: towed-diver categorical estimates per tow. None are openly available (see `sources.csv`).
- **citizen_science**: Eye on the Reef tourism-operator and rapid monitoring.
- **other**: Reef Health and Impact Surveys (RHIS) by GBRMPA, QPWS or crown-of-thorns control teams, which are
  rapid visual estimates in 5 m radius plots and not transects, plus in-situ records whose method is not specified.
  Eye on the Reef plots are averaged to sites (plots of one programme on the same reef and day within 300 m, single
  linkage; `method_detail` gives the number of plots), using the observer's total % of living coral bleached
  (`Total.blea`), not the compilers' `bleachPERC` (unweighted mean over 7 life forms with absent forms as 0, which
  understates extent). Tourism surveys have no `Total.blea` and Rapid surveys only a None/Low category, so their %
  is left empty.

## Bleaching value columns
- `bleaching_measure_original` and `bleaching_units`: the value exactly as reported, with its definition.
- `percent_bleached`: the % reported by the source, or a % computed arithmetically from the source's own colony or
  point counts. `percent_bleached_definition` gives the definition, for example whether recently dead colonies
  are included.
- `bleach_cat_0_4`: the category on the aerial scale, where the source provides one.
- `percent_bleached_converted`: filled only for categorical data with a documented mapping (`conversion_reference`).
  Aerial 0-4 is mapped to 0 / 5.5 / 20.5 / 45.5 / 80.5, the mid-points that Eakin et al. 2026 (Supplementary
  Data 1) use for the GBR aerial scores. GCBE3 ranges use that database's own mid-points. Treat these as coarse.

## Overlap flags (from 03)
- Coracle GBR rows are those with `Ecoregion_Name` containing "Great Barrier Reef", or inside the box 25S-9S,
  142E-155E with `Country_Name` Australia.
- Each reference set gets `<set>_nearest_site_km`, `_site_within5km`, `_obs_same_year_5km` and `_obs_same_ym_5km`
  (haversine distance). The sets are `coracle_panel`, `coracle_all` (all levels), `coracle_allpop` (all-levels
  file, Population rows) and `gcbd` (full GCBD from BCO-DMO).
- `likely_in_coracle` and `likely_in_gcbd` mean the same year-month, within 5 km, and an identical %.
- `possible_dup_other_source` marks an in-situ row with a row from another new source within 1 km in the same
  year-month.

## Caveats
- Aerial positions are reef centroid or label points, at 0.01° for 1998/2002, not survey points. The 63 JCU 2016
  in-water reefs carry reef positions only.
- The 1998/2002 aerial scores are already in GCBD as Donner records coded 5.5, 30.5 or 75%. Coracle does not use
  them because they have no `Bleaching_Level`. The GCBE3 Reef Check Australia rows for 2014-2015 are Coracle
  records.
- The new sources overlap each other. The GCBE3 AIMS (Cantin) rows duplicate the Cantin et al. AIMS in-water
  layers, and the Eye on the Reef and GBRMPA RHIS rows overlap: 200 of the 309 GBRMPA 2016 sites have an Eye on the Reef
  site on the same day within 500 m and are dropped by 04 (the Eye on the Reef value is kept). For 148 of them the
  closest-valued Eye on the Reef site mean is identical (within 0.05 points); for the rest the layers differ (up to
  78 points), so the choice of Eye on the Reef there is a convention. Deduplicate before any pooled use.
- AIMS in-water 2016/2017 (Cantin et al.): the class %s do not sum to 100 in 2 of 57 rows (2016) and 32 of 40 rows
  (2017, mostly inshore MMP stations); flagged "renormalised" in `percent_bleached_definition` and not used by 04.
- Baird 2016 in-water rows have `data_type` transect but only a category converted to the aerial scale
  (`percent_bleached_converted`); filter on `percent_bleached` (measured %), not on `data_type` alone.
- GCBE3 rows contributed by Angus Thompson (AIMS; 2 m / 5 m = MMP inshore, 6 m = LTMP offshore photo-transects) are
  most likely bleached coral as % of ALL benthic points, not % of coral: values are multiples of 1/1600 or 1/3000 and
  10-50x below co-located in-water surveys in 2016. Do not pool them with % of coral without coral cover; verify with AIMS.
- Data under CC BY-NC (JCU, Keppel) is for non-commercial use only. Cite every source (`citation` column).
- `data/raw` holds about 180 MB, mostly the extracted NESP rasters. Keep it out of git.
