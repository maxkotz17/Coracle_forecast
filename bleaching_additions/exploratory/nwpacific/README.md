# nwpacific_external

Additions to the v2 impact-model panel for the NW Pacific coral reef province (63: South China Sea, South Kuroshio, Tropical NW
Pacific, Warm Temperate NW Pacific). The Coracle panel's NW Pacific heat-stressed surveys are mostly Hong Kong Reef Check
(GCBD 2002-2019, slope ~0) and miss the region's documented mass-bleaching events. Data in `data/` (gitignored).

Sources:
- GCBE3 database: Supplementary Data 1 of Eakin et al. (2025) Nature Communications, doi:10.1038/s41467-025-67506-w
  (2014-2017; Guam, Northern Mariana Islands, Taiwan, Palau, Japan, ...). The rows of Tadashi Kimura (Monitoring Sites
  1000 data) are not used: they duplicate the source below and carry a year error (Sekisei Lagoon 2016 values dated 2015).
- Japan Ministry of the Environment Monitoring Sites 1000 coral reef survey, 2003-2017 (SAN01.zip, downloaded by the user
  from https://www.biodic.go.jp/moni1000/findings/data/index_file_coralreefs.html after the site's questionnaire). Cite
  as required by the data package: "Data ... provided in 2020 by Matsumoto T, Oki K, Nagata T, Iwao K, Kajiwara K,
  Yoshida M, Kimura T, Ueno M, Sasaki T, Kiyomoto M, Sunobe T, Hirabayashi I, Mezaki T, Dewa S, Dewa N, Nojima S in the
  Ministry of the Environment Monitoring Sites1000 Project (SAN01.zip, downloaded from
  http://www.biodic.go.jp/moni1000/findings/data/index.html)". The package asks users to consult the data providers if
  the data are essential to a paper's main argument. 2018-2024 data: on application to the Biodiversity Center of Japan
  (processed 2020-2025 spot data also in https://github.com/hirokifukui/marine-obs, Fukui bioRxiv 2026; not used yet).

| Script | Where | What |
|---|---|---|
| `01_download.py` | local | GCBE3 Supplementary Data 1 → `data/raw/` |
| `02_harmonise.py` | local | NW Pacific rows of both sources: numeric % only for GCBE3 (ranges dropped), Moni1000 small-value codes mapped (<1 → 0.5, <5 → 2.5, ...), Bali latitude sign fix, literal copies of Coracle surveys and cross-programme copies flagged → `data/nwp_harmonised.csv` |
| `03_extract_obs_dhw.py` | HPC | Nearest forecast location and observed monthly DHW (lags -6..5) → `data/nwp_obs_dhw.csv` |
| `04_additions.py` | local | As hawaii_external/04: sites = 0.5 km x programme x depth band, one per site-month, sites with >= 2 site-months, post-peak surveys excluded (DHW < half of the 6-month peak >= 4; additions_utils.py); observations > 10 km from a forecast location dropped (temperate Japan) → `data/nwp_additions_surveys.csv` |
| `05_compare_models.R` / `06_plot_diagnostics.py` | local | NW Pacific slope without / with the additions and per source → `figs/nwp_diagnostics.png`, `tables/compare_models.jpg` |
