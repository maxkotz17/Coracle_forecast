# bleaching_additions

Every bleaching observation added to the Coracle panel for the v2 impact models (53, 67) and the v2 validation sample
(26 v2) comes through this folder: one pipeline, one output file, `data/additions_surveys.csv`. Merged on 2026-11-09 (user)
from `gbr_external/`, `hawaii_external/`, `nwpacific_external/`, `Atlantic_external/`, `noaa_crw_external/` and `mermaid_topup/`.
The merged pipeline reproduces their outputs byte for byte. The one exception is the `impact_region` label of the NOAA
harmonised table, which now shows the single Coral Triangle province of 2026-11-06. The v2 fitting sample is unchanged
(24,403 surveys). Data (`data/`) and exploratory outputs are gitignored.

## Run order (`run_pipeline.sh`)

| Step | Script | Where | What |
|---|---|---|---|
| download | `01_download_gbr.py [--force]` | local | GBR open-access files (AIMS, JCU, eAtlas, Mendeley, BCO-DMO GCBD) → `data/gbr/raw/`, with URL, date and SHA-256 in `download_log.csv` |
| | `01_download_hawaii.py` | local | HCBC feature services 2014/15, 2015, 2019 → `data/hawaii/raw/` |
| | `01_download_gcbe3.py` | local | GCBE3 database (Eakin et al. 2025 Suppl. Data 1) → `data/nwpacific/raw/gcbe3.csv` (also used for Hawaii) |
| | `01_download_frrp.py` | local | Florida Reef Resilience Program DRM colony data → `data/atlantic/raw/` |
| local1 | `02_harmonise_gbr.py` | local | GBR sources on one schema → `data/gbr/gbr_bleaching_harmonised.csv`, `sources.csv` |
| | `02_harmonise_hawaii.py` | local | HCBC + GCBE3 Hawaii → `data/hawaii/hcbc_harmonised.csv` |
| | `02_harmonise_nwpacific.py` | local | Monitoring Sites 1000 + GCBE3 NW Pacific → `data/nwpacific/nwp_harmonised.csv` |
| | `02_harmonise_atlantic.py` | local | NOAA CRW database (Caribbean) + FRRP → `data/atlantic/atl_harmonised.csv` |
| | `03_overlap_coracle_gbr.py` | local | Overlap flags of the GBR observations vs Coracle and the full GCBD → `data/gbr/gbr_overlap_*.csv` |
| | `04_select_gbr.py` | local | GBR site-months (transect, RHIS, aerial; sites, one per site-month, Keppel 2020 post-peak rounds) → `data/gbr/coracle_additions_surveys.csv` |
| | `04_select_fiji.py [--force]` | local | MERMAID Fiji 2025-26 at existing Coracle sites (API response cached in `data/fiji/raw/`) → `data/fiji/fiji_surveys.csv` |
| | `05_harmonise_noaa_crw.py` | local | NOAA CRW database, other provinces, without literal copies of Coracle and of ALL the sources above → `data/noaa_crw/noaa_harmonised.csv` |
| hpc / fetch | `06_extract_obs_dhw.py [source ...\|all] [gbr_all]` | **HPC** | Nearest forecast location and observed CoralTemp monthly DHW (lags -6..5) for every source; GBR and Fiji also post-peak flag and `keep` → `data/<source>/*_obs_dhw.csv`, `data/gbr/coracle_additions_dhw.csv`; `gbr_all`: all GBR observations (exploratory tables). 4 CPUs, ~5 min |
| local2 | `07_additions_hawaii.py` | local | Hawaii site-months (sites = 0.5 km × programme × depth band, >= 2 site-months, post-peak rule + documented ASU December 2019 rounds) → `data/hawaii/hawaii_additions_surveys.csv` |
| | `07_additions.py <nwpacific\|atlantic\|noaa_crw> [MAX_KM]` | local | Same rules for the other sources → `data/<source>/<prefix>_additions_surveys.csv` |
| | `08_combine.py` | local | **All sources in one file** → `data/additions_surveys.csv` (copied to the HPC for 26 v2) |
| | `09_record_checksums.py` | local | SHA-256 of raw and derived files → `checksums.sha256` (tracked; check with `sha256sum -c checksums.sha256`) |

Then refit: `Rscript 53_impact_models_v2.R` (and 67), on the HPC `26_survey_forecast_dhw.py v2`, and the validation chain
(`submission_scripts/run_v2_validation_forecast.sh`).

User-supplied raw files (the scripts cannot download them): `data/noaa_gcbd/Global_Coral_Bleaching_Database.csv` and its
description docx (NOAA CRW, Spady et al.; provided 2026-10-30), and `data/nwpacific/raw/moni1000/SAN01/{results_2003-2017,spots}.xlsx`
(Monitoring Sites 1000 SAN01.zip, downloaded after the site's questionnaire; see `exploratory/nwpacific/README.md` for the
required citation).

## Output: `data/additions_surveys.csv`

One row per candidate site-month, sources in the order gbr, hawaii, nwpacific, atlantic, noaa_crw, fiji (2026-11-09:
20,349 candidates, of which 13,623 enter the panel: GBR 3,983, Hawaii 241, NW Pacific 4,071, Atlantic 4,737, NOAA CRW 584, Fiji 7).
- `addition`: source; `dataset`: label in the benchmark panel of 53 (`gbr_external_<survey type>` for the GBR, kept for
  continuity of existing outputs; otherwise = `addition`); a source's own `dataset` column is renamed `source_dataset`.
- `keep`: enters the panel (readers also require a DHW); `DHW`, `dhw_lag<k>`, `peak6`, `post_peak`.
- Coracle columns (`Site_ID`, `Latitude_Degrees`, `Longitude_Degrees`, `Date_Year`, `Date_Month`, `Percent_Bleached`,
  `Ecoregion_Name`, `Realm_Name`, `coord_id`, ...) plus each source's own columns.
- Site_ID ranges: GBR 900000 / 950000 (aerial), Hawaii 980000, NW Pacific 990000, Atlantic 1100000, NOAA CRW 1200000; Fiji keeps
  the Coracle Site_ID.

Readers: `../panel_additions.R` (53, 66, 67 and the exploratory comparisons; `options(panel_additions = c(...))` restricts
the sources), `../26_survey_forecast_dhw.py v2`, `../74_benchmark_sources_table.py`.

## Rules (user decisions; details in the per-source READMEs)
- Shared rules for every source outside the Coracle panel (`additions_utils.py`, `../data_exclusions.txt` 2.5,
  `../review_external_additions.txt`): post-peak = maximum DHW of the previous 6 months >= 4 and DHW below half of it
  (every site-month, first visits too; never on the bleaching value); literal copies (same year-month, <= 5 km, % within
  0.5) removed across ALL sources; cross-programme literal copies within a database (<= 0.5 km) = double submissions;
  programme-name variants merged.
- Sites = 0.5 km clusters × programme × depth band (<= 6 m vs deeper), one observation per site-month (averaged), sites with
  >= 2 site-months; observations > 10 km from a forecast location dropped; extent only (% of colonies / cover bleached).
- Peak bleaching only: documented post-peak rounds excluded (GBR Keppel June / October 2020, Hawaii ASU December 2019).
- Sources and the search for further data: `../data_sources_search.md`.

## Exploratory analyses (`exploratory/<source>/`)
Per-source documentation and analyses that are not part of the pipeline, run from inside their folder (they read the
pipeline's data from `../../data/<source>/` and write their own `data/`, `figs/`, `tables/`):
- `gbr/`: README with the GBR data decisions (overlap policy, data types, value columns), external review, impact-model
  variants with the GBR additions (06, 07, 11), summary tables (08, 12), Coracle-format CSVs (10), aerial footprint and
  aerial vs in-water (13-17; 14 on the HPC), latitude and thermal-history interactions (18-19, 22-24; 22 on the HPC),
  binned and sigmoid models (20-21, 25-26).
- `hawaii/`, `nwpacific/`, `atlantic/`, `noaa_crw/`: README (sources, credits, results when added) and the comparison
  of the province slopes without / with the additions (05, run from the project root; 06 plots).

Script names in the per-source READMEs are those before the merge:

| Before 2026-11-09 | Now |
|---|---|
| `gbr_external/01-04`, `05_extract_obs_dhw.py`, `09` | `01_download_gbr`, `02_harmonise_gbr`, `03_overlap_coracle_gbr`, `04_select_gbr`, `06 gbr` / `06 gbr_all`, `09` |
| `gbr_external/06-08, 10-26` | `exploratory/gbr/` (same numbers) |
| `hawaii_external/01-04` | `01_download_hawaii`, `02_harmonise_hawaii`, `06 hawaii`, `07_additions_hawaii` |
| `nwpacific_external/01-04` | `01_download_gcbe3`, `02_harmonise_nwpacific`, `06 nwpacific`, `07_additions nwpacific` |
| `Atlantic_external/01-04` | `01_download_frrp`, `02_harmonise_atlantic`, `06 atlantic`, `07_additions atlantic` |
| `noaa_crw_external/02-04` | `05_harmonise_noaa_crw`, `06 noaa_crw`, `07_additions noaa_crw` |
| `mermaid_topup/01-02` | `04_select_fiji`, `06 fiji` (DHW now in `fiji_obs_dhw.csv`, merged by 08) |
| `*/05_compare_models.R`, `*/06_plot_diagnostics.py` | `exploratory/<source>/` |
| `additions_utils.py` (project root) | `bleaching_additions/additions_utils.py` |
