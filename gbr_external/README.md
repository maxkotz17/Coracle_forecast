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

Python: pandas, numpy, scipy, geopandas (shapefiles), openpyxl and requests.

## Data types (`data_type`)
- **transect**: in-water quantitative survey along transects, quadrats or plots, giving the % of colonies, or of
  hard-coral points or cover, that are bleached at a site. This includes belt transects, photo-transects,
  point-intercept and photogrammetry plots, and it is the type comparable to GCBD `Percent_Bleached` at Population
  level. Where `method_detail` says "inferred", the method is not stated in the source.
- **aerial**: reef-level visual score from aircraft at about 150 m, on categories 0-4 (<1, 1-10, 10-30, 30-60
  and >60% of coral bleached). The 2020 survey uses 6 classes (0-5) that are not defined in its data package.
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
  layers, and the Eye on the Reef and GBRMPA RHIS rows overlap: 200 of the 309 GBRMPA 2016 sites match an Eye on the Reef site
  on the same day within 500 m with identical site-mean % (the GBRMPA file is a subset of Eye on the Reef).
  Deduplicate before any pooled use.
- AIMS in-water 2016/2017 (Cantin et al.): the class %s do not sum to 100 in 2 of 57 rows (2016) and 32 of 40 rows
  (2017, mostly inshore MMP stations); there they are renormalised to their sum (flagged in `percent_bleached_definition`).
- GCBE3 rows contributed by Angus Thompson (AIMS; 2 m / 5 m = MMP inshore, 6 m = LTMP offshore photo-transects) are
  most likely bleached coral as % of ALL benthic points, not % of coral: values are multiples of 1/1600 or 1/3000 and
  10-50x below co-located in-water surveys in 2016. Do not pool them with % of coral without coral cover; verify with AIMS.
- Data under CC BY-NC (JCU, Keppel) is for non-commercial use only. Cite every source (`citation` column).
- `data/raw` holds about 180 MB, mostly the extracted NESP rasters. Keep it out of git.
