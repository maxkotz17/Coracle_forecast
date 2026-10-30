# noaa_crw_external

NOAA Coral Reef Watch Global Coral Bleaching Database (Spady et al.; file in ../Atlantic_external/) for the impact regions
other than the Caribbean (Atlantic_external) and the GBR (gbr_external). Same rules as Atlantic_external (extent only,
numeric % with a month, <= 10 km from a forecast location, non-survey records removed, literal copies of Coracle surveys
and programmes mostly in Coracle (Reef Check) dropped, sites with >= 2 site-months, post-peak repeat rounds excluded), and
no double counting with the other additions: literal copies of the Hawaii / NW Pacific additions removed, Hawaii and NW
Pacific rows of 2014-2017 (the GCBE3 effort, already used) and Tadashi Kimura rows dropped.

| Script | Where | What |
|---|---|---|
| `02_harmonise.py` | local | → `data/noaa_harmonised.csv` |
| `03_extract_obs_dhw.py` | HPC | Nearest forecast location (global k-d tree on the sphere), observed monthly DHW, lags → `data/noaa_obs_dhw.csv` |
| `04_additions.py` | local | → `data/noaa_additions_surveys.csv` (Site_IDs from 1200000) |
| `05_compare_models.R` | local | Regional linear slopes before / with the additions → `data/compare_models.csv` |

Result (2026-10-30): 636 site-months at 210 repeat sites (SW Pacific & E Indo-Pacific 297, southern Coral Triangle 163,
Western Indian Ocean 89, northern & eastern Coral Triangle 52, Red Sea 35); slopes change by < 0.2 %/DHW.
