# hawaii_external

Candidate addition to the v2 impact-model panel: Hawaii Coral Bleaching Collaborative (HCBC) bleaching observations
for the 2014, 2015 and 2019 events (https://hcbc-uhm.hub.arcgis.com/pages/data; public ArcGIS feature services).
The Coracle panel has only 62 Hawaii surveys (GCBD 2003-2010, all at DHW 0). Data in `data/` (gitignored).

| Script | Where | What |
|---|---|---|
| `01_download.py` | local | Feature services HCBC_2019_Observations, HCBC_2015_Observations, PacIOOS_HCBC_2014_15_Observations → `data/raw/` |
| `02_harmonise.py` | local | One table: % of colonies bleached (2015 PctAffected, 2014 site means) and % of coral cover bleached (2019 F_CoralBleached); 2019 bin-only rows dropped (user 2026-10-30); organisation names harmonised across years (`org_h`); one longitude sign error fixed → `data/hcbc_harmonised.csv` (1,979 observations) |
| `03_extract_obs_dhw.py` | HPC | Nearest forecast location (all within 3.9 km) and observed CoralTemp monthly DHW of the survey month, lags -6..5 → `data/hcbc_obs_dhw.csv` |

Credit: HCBC and the data owners (Hawaii DLNR Division of Aquatic Resources, NOAA PIFSC Ecosystem Sciences Division /
CREP, The Nature Conservancy Hawaii, HIMB, ASU, NPS PACN, UH Manoa, HIHWNMS, SIO).

Open (2026-10-30): site definition (gbr_external precedent: 0.5 km clusters x programme x depth band, one observation
per site-month), post-peak rule of `../additions_utils.py` (since 2026-10-30; DHW < half of the 6-month peak >= 4) plus the
documented ASU December 2019 rounds (`data_exclusions.txt` 2.4), then add to the panel (as gbr_external 04) and refit.
