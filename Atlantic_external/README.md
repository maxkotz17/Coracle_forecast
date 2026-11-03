# Atlantic_external

Additions to the v2 impact-model panel for the Caribbean (Tropical Atlantic) coral reef province from the NOAA Coral Reef Watch
Global Coral Bleaching Database (Spady et al.; `Global_Coral_Bleaching_Database.csv` and its description docx, provided by
the user 2026-10-30; 1963-2020; gitignored). The database merges CRW's own compilation, Donner et al. (2017) and the
2014-2017 GCBE3 effort (so its Pacific rows largely duplicate nwpacific_external / hawaii_external sources).

Checks (user 2026-10-30): (i) PERCENT_BLEACHED is extent (% of coral cover or of colonies bleached; no intensity indices);
pale colonies are excluded by the Florida Reef Resilience Program and included by the 2005 Caribbean contributors, constant
within a programme (absorbed by the site fixed effects). (ii) Overlap with Coracle: literal copies removed, and Reef Check
dropped entirely (86-97% literal copies; the rest are the same surveys with different rounding). Since the review of
2026-10-30: programme-name variants merged (e.g. VI TCRMP = US Virgin Islands TCRMP) and cross-programme literal copies at
the same position (double submissions) dropped (`../additions_utils.py`). (iii) Only repeat
observations: sites with >= 2 site-months.

| Script | Where | What |
|---|---|---|
| `02_harmonise.py` | local | Tropical Atlantic rows: numeric % with a month, within 10 km of a forecast location, non-survey records and exact duplicates removed, overlap with Coracle → `data/atl_harmonised.csv` |
| `03_extract_obs_dhw.py` | HPC | Nearest forecast location and observed monthly DHW (lags -6..5) → `data/atl_obs_dhw.csv` |
| `04_additions.py` | local | As nwpacific_external/04: sites = 0.5 km x programme x depth band, one per site-month, >= 2 site-months, post-peak surveys excluded (DHW < half of the 6-month peak >= 4; additions_utils.py) → `data/atl_additions_surveys.csv` (Site_IDs from 1100000) |
| `05_compare_models.R` / `06_plot_diagnostics.py` | local | Caribbean slope without / with the additions and by programme → `figs/atl_diagnostics.png`, `tables/compare_models.jpg` |
