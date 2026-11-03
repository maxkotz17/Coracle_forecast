# Plan: aerial surveys as the new bleaching baseline

Status: agreed 2026-10-29; Stage 1 in progress. Each stage ends with a checkpoint where we review results together
before the next stage starts. All work goes into new scripts/files; existing results stay untouched until the
baseline switch in Stage 3 (and are kept as a named variant even then).

Current evidence (gbr_external, extravars baseline):

| Data | GBR slope (± SE) | GBR n | Global DHW:abs_lat | Global slope at 13° |
|---|---|---|---|---|
| Coracle | 4.09 ± 0.83 | 438 | -0.130 | 2.21 |
| + transects/RHIS | 4.71 ± 1.38 | 1,082 | -0.109 | 2.89 |
| + aerial (1998, 2002, 2016, 2017, 2020) | 6.20 ± 0.54 | 4,449 | -0.005 | 4.57 |

With aerial added, the GBR is 4,511 of 14,925 panel rows (30%), so it can dominate the global fit.

---

## Stage 1: bleaching data

**1a. Aerial surveys elsewhere (literature/data search, sub-agent)**
- Targets:
  - Caribbean / NOAA: Florida Keys, Puerto Rico/USVI, Mesoamerican Reef.
  - Torres Strait and Coral Sea (JCU/AIMS aerial 2016, 2017, 2020, 2024).
  - Western Australia (Kimberley 2016).
  - Hawaii, New Caledonia, Red Sea, Maldives/Chagos.
  - Also the GBR 2022 and 2024 aerial reef-level data. We hold only the AIMS 2024 report, not reef-level data.
- For each source, record:
  - platform (aircraft, drone, satellite) and altitude;
  - scoring scale and its % ranges;
  - unit of assessment (whole reef or transect);
  - years and months;
  - number of reefs;
  - public availability, licence and DOI;
  - whether the data are already in GCBD/Coracle (to avoid double counting).
- Output: `gbr_external/` (or a new `aerial_external/`) source table + download scripts, reproducible as before.
- Rule: same treatment as the GBR aerial data. That means category mid-points (Eakin), one observation per reef-month, no post-peak rounds, and only identical % values dropped where they duplicate Coracle.

**1b. Spatial footprint of aerial observations**
- Get the GBRMPA reef outlines (GBR Features layer, which carries the reef IDs we use as aerial site IDs) and compute per reef:
  - area;
  - maximum dimension;
  - number of CoralTemp 5 km cells the outline intersects.
- Check how each aerial reef was located (centroid vs survey point) and how far that point is from the CoralTemp cell used for DHW.
- DHW heterogeneity: for each aerial reef-month, the spread (SD, max − min) of DHW across the intersected cells vs the single-cell DHW we use. Compare this with the DHW spread within the 0.5 km in-water site clusters.
- Proposed criterion, to be agreed: keep reefs with maximum dimension ≤ ~10 km (≈ 2 cells) or DHW range across cells ≤ 1 °C-week. Then fit the model with all reefs vs criterion-passing reefs as a sensitivity.

**1c. Aerial vs in-water consistency (calibration check)**
- Use reef-months where an aerial score and an in-water survey (Coracle, transect or RHIS) coincide (overlap code in `03`, within ~5 km, same month ± 1).
- Report:
  - in-water % vs aerial mid-point by category (median, IQR);
  - bias;
  - rank correlation.
- Repeat with the alternative mid-point conventions (GCBD 5.5 / 30.5 / 75).
- This tests whether the Eakin mid-points place aerial % on the same scale as our in-water extent metrics. It matters because the model is linear in %, so a scale offset changes the slope directly.

**Results so far (2026-10-29)**
- 1b (13, 14): 1,074 of 1,078 aerial reefs matched to outlines; max dimension median 3.5 km (90% <= 10.5 km), median
  2 CoralTemp cells. DHW range across a reef's cells in the survey month: median 0.22, 87% <= 1 °C-week; the DHW used
  (05) vs the reef-area-weighted mean: r = 0.999, median |diff| 0.02, 95% <= 0.31. Reefs > 20 km (86 obs): range
  median 1.3 but |diff| still median 0.10. Footprint is not a concern for DHW; a size filter is optional (sensitivity).
  Data issues: 18-041 (two polygons, 112 km), 21-059 (position 102 km from outline).
- 1c (15): 124 aerial scores on 77 reefs (2016/17, mostly RHIS) with in-water partners on the same reef: rank
  agreement Spearman 0.61, but Eakin mid-points ~11-12 points above in-water on average; in-water median by category
  ~20 / 15 / 14 / 34 / 63 vs 0 / 5.5 / 20.5 / 45.5 / 80.5. Options: keep mid-points / calibrate to in-water / both.

- 1c by in-water depth (15-17): in-water partners are almost all shallow (RHIS median 3 m); <= 6 m only: gap 11.9
  (vs 12.3 all), in range 49%, rho 0.60 -> depth does not explain the offset (> 6 m: gap 16.6, n = 18). By in-water
  source (same reef, <= 6 m): Coracle/GCBD gap 0.7 (15 pairs), RHIS 11.8 (332), transect 11.4 (21); 2016 gap 8.3 vs 2017 14.6.
  2020 classes corrected to the AIMS 6-class scale (75.5 / 95): GBR slope 6.20 -> 6.26.
- 1a (aerial_sources_review.md): no open, reef-level, repeat-survey aerial data outside the GBR (GCBE3/GCBD aerial rows
  are all GBR/Torres Strait and already held). WA 2025 (AIMS/DBCA, aerial per habitat zone, no repeats) downloaded for
  calibration/validation only. GBR 2022 (719 reefs) and 2024 (1,080) reef-level scores exist but are not public:
  request from AIMS/GBRMPA. 2020 file: classes 0-5, bin.score = classes 3-5, consistent with the AIMS 6-class scale
  (4 = 61-90%, 5 = >90%; 110 reefs in class 5) -> mid-point sensitivity 75.5 / 95 vs 80.5.

**Checkpoint 1 decisions (2026-10-29, user):**
- No non-GBR aerial data (none usable); WA 2025 not used (no repeat surveys). GBR 2022/2024 requested from AIMS (N. Cantin).
- Keep the Eakin et al. 2026 mid-points (2020 on the 6-class scale: 75.5 / 95). Rationale: in-water medians fall within
  the aerial category ranges (shallow sites), the scatter of single in-water surveys is wide, and the 2020 6-class
  scores imply a mean of ~84% within the >60% class (150 reefs at 61-90%, 110 at >90%), supporting 80.5. In-water
  surveys read higher at low aerial classes (possible preference for surveying bleached patches; aerial may miss light
  bleaching). In-water-calibrated mapping kept as a Stage 2 sensitivity.
- Keep all reefs (footprint not a concern); <= 10 km reefs as a sensitivity.

**Checkpoint 1:**
- which non-GBR aerial data to add;
- the footprint filter;
- the category-to-% mapping;
- the final CSV `Coracle_extravars_plus_<...>.csv`.

## Stage 2: impact model

**2a. Latitude interaction**
Fit `Percent_Bleached ~ DHW + DHW:abs_lat | Site + Year + Ecoregion^Month` on each of the following, and tabulate β_DHW, β_DHW:lat (SE) and N:
- (i) the current Coracle panel;
- (ii) Coracle without the GBR;
- (iii) the new baseline;
- (iv) the new baseline without the GBR (= (ii) plus any non-GBR additions from 1a);
- (v) the GBR only (Coracle, + transects/RHIS, + aerial; the GBR spans ~10–24° S);
- (vi) each region with a usable latitude range (e.g. ≥ 4° and ≥ 2 sites per degree band): Caribbean, East Africa, Coral Triangle, Red Sea, SW Pacific.

Sensitivities:
- leave-one-region-out global fits;
- region-balanced weights (each region weighted equally), so the GBR's 30% share can't set the global interaction alone;
- the GBR with aerial only vs in-water only.

Question to answer: is the interaction a cross-region contrast (low-latitude regions bleaching more per DHW)? If so, the GBR aerial data (steep slope at 14–24°) may cancel it rather than reveal it as spurious. Or does it also hold within regions?

**2a results (18/19; `figs/latitude_interaction.png`, `tables/table_latitude_interaction.jpg`)**
- Coracle: DHW:|lat| = -0.130 (0.045), robust to dropping any region (-0.11 to -0.15) and to region-balanced weights (-0.151).
- New baseline: 0.004 (0.110); without the GBR -0.133 (0.043); region-balanced weights -0.172 (0.059). The interaction
  vanishes only because the GBR (36% of surveys, steep slope at 10-24 deg) dominates the fit.
- Within regions the interaction is not negative: Coral Triangle +0.91 (0.27), GBR +0.34 (0.17; aerial only +0.34,
  in-water +0.38), Caribbean +0.22 (0.14), others ~0 (East Africa -0.07, Red Sea -0.07, SW Pacific -0.05). Ecoregions:
  noisy, mostly positive or n.s. -> the global interaction is a cross-region contrast in sensitivity, not a within-region
  latitude gradient. Aerial sensitivities (calibrated %, reefs <= 10 km) change nothing.
- User (2026-10-29): no per-ecoregion fits (too little data); "regions" = the 8 large regions. Ecoregion fits removed.

**2a follow-up: thermal history (22-24; `figs/thermal_interaction.png`)**
- DHW SD / hotspot SD 1985-2004 (Coracle 08 recipe; reproduced exactly at Coracle sites), standardised; per SD:
  global Coracle: |lat| -0.89 (0.31), DHW SD -0.26 (0.37), hotspot SD -0.61 (0.27); new baseline region-balanced:
  |lat| -1.18 (0.41), DHW SD +0.21 (0.56), hotspot SD -0.03 (0.65) -> thermal history does not explain the
  cross-region contrast that |lat| captures. Within regions: DHW SD mostly negative but n.s. (Caribbean -0.72 (0.41),
  Other -1.0 (0.62)); GBR positive for all three (|lat| +2.3, DHW SD +1.3, hotspot SD +1.7, all significant). No
  consistent within-region picture; GBR stands out.

**2b. Non-parametric binned FE models per region/ecoregion (Coracle Fig. 1 style)**
- Coracle 08 spec: `i(DHW_bin) [+ i(DHW_bin, abs_lat)] | Site + Year`, bins 0.5-wide to 6, then 6–8 and ≥ 8, Conley 200 km.
- Per region, use coarser bins where sparse: e.g. 0–1, 1–2, 2–4, 4–6, 6–8, ≥ 8, merging bins with < ~30 obs.
- Add Ecoregion^Month where the region has several ecoregions.
- Figure: binned coefficients ± 95% CI with the linear fit overlaid, one panel per region, plus global with and without aerial.
- The GBR is shown for in-water only vs + aerial.

**2b results (20/21; `figs/binned_models.png`, `tables/table_binned_models.jpg`)**
- Response roughly linear above ~2-4 DHW, flat below (bins 1-2 and 2-4 near 0 in most regions; linear fits anchored at
  the reference bin overstate bleaching at 2-4 DHW): threshold-like onset, then ~linear. Bins widen with DHW because
  surveys thin out (histograms under each panel); >= 30 surveys per bin.
- GBR: in-water bins (Coracle + transects + RHIS) and the new baseline agree within CIs at 4-8 DHW (20.6 / 28.8 vs
  24.5 / 37.3); aerial mainly adds precision and the >= 8 bin (51 vs 27, in-water CI 4-50).
- Flat in SW Pacific, Red Sea, Other; Caribbean shallow (8 at 4-8, 28 at >= 8); Coral Triangle and East Africa steeper.
- Global: Coracle 17 at >= 8 DHW vs new baseline 42.

**2b follow-up: finer bins (20/21 `fine`; `figs/binned_models_fine.png`)** - 1-DHW bins to 8: GBR binned estimates run
~parallel to the linear fit above ~4 DHW (2.9-9.5 DHW: 6.6 vs linear 6.26 %/DHW), 3-5 points below it; the gap opens
at 1-4 DHW (-5 to -9): little bleaching up to ~2-3 DHW, then a steep rise. Same in the global panel. The linear
model (zero-DHW baseline) therefore over-predicts bleaching levels at 1-4 DHW; attributable changes (slope x dDHW)
are unaffected above ~3 DHW.
- User decision (2026-10-29): regional models (DHW only) as the main specification.

**2b follow-up: sigmoid (25/26; drawn in `figs/binned_models.png`, `tables/table_sigmoid.jpg`)** - user: fine bins for
global/GBR, coarse elsewhere; sigmoid A/(1+exp(-(DHW-x0)/s)) + FE via fixest feNmlm, global and GBR only:
global A 48.6 (6.0), x0 5.8 (0.7), s 1.5 (0.3), dBIC -408 vs linear; GBR A 70 (20), x0 5.4 (0.6), s 2.2 (0.9),
dBIC -38. Follows the binned estimates (slow start, steep 3-8 DHW, levelling off); FE still cancel in attribution
(f(DHW_f) - f(DHW_cf)); zero-DHW baseline f(DHW) - f(0).

**2c. Choose the model specification**
Options:
- keep DHW:|lat|;
- drop it (DHW only);
- use regional models.

Base the choice on 2a, 2b and the year-blocked CV RMSE already in `07`.

**Checkpoint 2:**
- the new baseline data and specification;
- `07_regional_impact_models.R` reads the new CSV;
- `model_outputs/` is written under a baseline tag;
- impact curves and data tables are regenerated.

**Checkpoint 2 decisions (2026-10-29, user):** main specification `v2_mixed` = new baseline (Coracle + GBR transects,
RHIS, aerial); regional models: GBR sigmoid; Caribbean, Coral Triangle, East Africa, SW Pacific, Red Sea linear (DHW
only); global sigmoid as the fallback for regions without enough data (Eastern Indo-Pacific, Other). Sensitivity
`v2_linear` = linear DHW-only in all regions, global linear DHW-only fallback. Comparison variant `coracle_v1` = current
global linear + DHW:|lat| on the Coracle panel (existing outputs, unchanged).

## Stage 3: hindcast evaluation with the new baseline

Steps:
- **Surveys:** forecast DHW at the new survey sites (`26` on the HPC; aerial reefs already carry `coord_id`).
- **LOYO refits:** of the chosen spec (`37`).
- **Three forecast products, all scored leave-one-year-out:**
  - (P1) ≥ 50% of realisations predict ≥ 10% (zero baseline);
  - (P2) ≥ k realisations, k tuned per lead to frequency bias = 1 (`41`);
  - (P3) ≥ 50% rule with the LOYO fixed effects added back in (`43`/`44`).
- **Metrics for each product (`47`/`40` layout):** ROC area of p, BSS vs climatology (LOYO base rate), SEDI, H, F, FAR, frequency bias.
  - Strata: all / El Niño / non-El Niño, per lead.
  - Intervals: year bootstrap.
  - Also per region.
- **Supporting figures:** regenerate 28 (R², coefficient by lead), 33 d/e and 42 (survey table).

**Implementation (Stage 3)**
1. HPC `26_survey_forecast_dhw.py v2`: validation surveys = Coracle Population surveys (allpop, same survey ids) + new
   GBR surveys (gbr_external 04, ids appended) -> `surveys_v2.csv`, `survey_forecast_dhw_v2.parquet` (members 0-24,
   leads 1-7), `survey_clim_dhw_v2.csv` (site x calendar-month mean observed DHW 1985-2024; was ad hoc before).
2. Local `53_impact_models_v2.R`: both specs, full fit + leave-one-year-out refit per survey year, parameters and
   covariances -> `model_outputs/<spec>/`; fixed effects for P3.
3. `impact.py`: one function for heat-driven bleaching f(DHW) - f(0) per spec and region (linear / sigmoid / v1 lat),
   parameter draws; region -> model: Coral_Triangle_S/NE -> Coral Triangle model, Eastern_Indo_Pacific / Other ->
   global; surveys by forecast-location region (location_regions.csv).
4. Hindcast scripts (31 loyo, 41, 43/44, 47, 40) take a spec argument; outputs to `model_outputs/<spec>/` and
   `figs/hindcast_validation/<spec>/`; coracle_v1 paths unchanged.

**Stage 3 results and decisions (2026-10-29)** (`figs/hindcast_validation/v2_mixed/bleaching_products[_regions].png`)
- v2_mixed, all surveys, LOYO: ROC 0.81 (lead 0-1) / 0.77-0.79 (leads 4-7); 50% rule frequency bias 0.96 at lead 0,
  0.16 at lead 7. Why no under-calling (55, `tables/bias_decomposition.jpg`): dropping DHW x |lat| (v1 needed 10.5 DHW
  for 10% at 22 deg) + the bleaching-rich new GBR surveys (65% of events); Coracle surveys alone still 0.54.
- Long-lead under-calling: single-member bias falls to ~0.5 from lead 3 (members miss the extreme heat at bleaching
  surveys) and the 50% rule adds ensemble spread (DHW >= 4 over all cells: single member 1.05-1.15, 50% rule 0.67).
- User decisions: products = 50% agreement + k tuned per region (GBR, Caribbean, Coral Triangle, other regions
  pooled); fixed-effect baseline product dropped. Regional k (median LOYO): GBR 0.84 (lead 0) to 0.13-0.23 (leads
  3-7); Coral Triangle 0.23-0.31; Caribbean 0.01-0.16; other 0.01-0.28.

- Significance (user 2026-10-29): LOYO point estimates in main figures; filled = better than 1000 year-shuffled random
  forecasts (56, Jacox et al. 2022 style; BSS/SEDI also > 0); year-resampled intervals only in the SI (`_ci` figures).

Watch:
- Aerial-heavy years (2016: 814, 2020: 894, 1998, 2002) dominate the survey counts. The year bootstrap handles the uncertainty, but report how much the GBR drives pooled scores (all vs non-GBR).
- P3 for new sites: aerial reefs with ≥ 2 years get their own site FE; others get the ecoregion-mean FE (as `44`).

**Checkpoint 3:** choose the main product; the other two go to the SI.

**FIXED 2026-10-29 (63, impact_regions.csv; Stage 3 rerun). Consequence: East Africa slope 3.41 -> -1.89 (SE 2.18; 619 surveys): ~130 MERMAID Madagascar surveys (name variants, before fitted in the global model) now in East Africa; without them 3.39. RESOLVED 2026-10-29 (65, data_exclusions.txt): the negative slope came from Tanzania Jul-Nov 2024 post-peak mortality surveys (MERMAID: 40-64% recently dead, ~0% bleached, DHW ~0 after 8-13.5 DHW) and Madagascar 2016 surveys without a pale category (no DHW signal across sites); both excluded (targeted, option a) -> East Africa 4.79 (1.90), global linear 4.77; general post-peak rule = sensitivity (66). Stage 3 rerun.** Was: region definitions differ between fitting (53: Coracle ecoregion names,
lists of 06/07) and application (impact.py: forecast regions of 15 / location_regions). 632 of 14,925 validation surveys
(4%) get a different model than they were fitted with: Southern Red Sea / Gulf of Aden (fitted Red Sea, applied global),
Mayotte and Comoros / South Madagascar (fitted East Africa, applied global), name variants (e.g. 'Sulu Sea, Philippines'
not in the Coral Triangle list). Fix: fit 53 on the forecast regions of each survey's location (location_regions), so
fitting and application use one definition; rerun Stage 3.

**CHANGED 2026-10-30 (user, after 67/68 `figs/hindcast_validation/binned_linear_sigmoid.png`):** sigmoid only for GBR and
global (other regions: Delta BIC negative only for East Africa and Coral Triangle, where the sigmoid is not credible: East
Africa plateau from 31 surveys at >= 8 DHW, A = 46 +- 24; Coral Triangle A at the bound 100, x0 = 9.5 beyond the data). Other
reefs (coral reef provinces Other + Eastern Indo-Pacific) get their own linear model (0.55 +- 0.48 %/DHW) instead of the global
fallback (GBR-dominated, 4.77). SW Pacific and Red Sea keep their own (flat) models. Stage 3 and 4 rerun.

**CHANGED again 2026-10-30 (user): regions = groups of MEOW provinces (63)**, replacing 07's ecoregion lists and the
interim "Other reefs" model: Tropical Atlantic, GBR, Coral Triangle (+ Sahul, NW / W Central Australian Shelf),
Western Indian Ocean (+ Central Indian Ocean Islands, Indian shelf, Bay of Bengal), Red Sea & Arabia, NW Pacific, SW
Pacific & E Indo-Pacific; Tropical Eastern Pacific: no bleaching model (DHW forecast and attribution only). Slopes
(%/DHW): Caribbean 2.17, Coral Triangle 3.70, Western Indian Ocean 4.84, SW Pacific & E Indo-Pacific 0.10, Red Sea &
Arabia 0.15, NW Pacific -0.02; GBR and global sigmoid. Coral Triangle split tested (68 ct_split): S 4.72 (1.23) vs NE
2.33 (0.84). Next: Hawaii HCBC 2014/2015/2019 surveys (candidate addition), forecast regions aligned, then Stage 3 and 4
rerun.

**STATUS 2026-10-30 (end of day) and open items for next week:**
- Done: benchmark panel (`data/benchmark_bleaching_panel_v2.csv`, 24,821 surveys: Coracle + gbr_external + hawaii_external,
  nwpacific_external, Atlantic_external (incl. FRRP 2005-2024), noaa_crw_external, mermaid_topup); regions = MEOW province
  groups (63, 70: forecast regions = coral reef provinces); v2_mixed forms by Delta BIC (sigmoid: GBR, NW Pacific, WIO, both CT
  parts; linear: Tropical Atlantic); no bleaching for Red Sea & Arabia, SW Pacific & E Indo-Pacific, Tropical E Pacific;
  hindcast validation rerun (26 v2 with additions, 41/47/56, k per coral reef province, thresholds 10% and 40%, ROC on the
  continuous score for forecasts and climatology); significance tests: year shuffle (56), random-year exposure and full
  system (71/72), climatology permutation (73); user's choice for the main figure: `skill_overview_sig-full_allyears.png`.
- Open: (1) spatial cross-validation (leave-one-ecoregion-out; ~3-16 surveyed ecoregions per region; NW Pacific 82% South
  Kuroshio, Tropical Atlantic 54% Floridian, GBR 3 ecoregions) - discuss early next week; (2) exposure rule for the forecast
  products (50% / k per region and lead tuned on all years - needs a per-region all-years k in 41 / El Nino k); (3) forecast
  rerun on the new basis (19/20 on the HPC with 10% / 40% thresholds and new regions; 09/12/21/35/52/62); (4) 54/60 default
  significance -> full system; captions (null median vs 97.5th percentile, few El Nino years); (5) t20 outputs superseded.

## Stage 4: forecasts with the new baseline

**DONE 2026-10-30 (user go-ahead): 19 `<tag> v2_mixed` on the HPC for inits 2026-05 to 2026-10; time series + GIF (09/52), combined attribution maps (12), monthly forecast maps + GIF (62) in `figs/Nino_forecast/v2_mixed/`. Exposure: 50% rule (regional tuned k not applied to maps). Not yet regenerated with v2: FAFR / exceedance curves (14/20/21/35), impact curves (10/34), site products (08).**

- **HPC:** `08` and `19` for inits 2026-05 to 2026-10 with the new coefficients (and per-product bleaching rules).
- **Local:** regenerate 09/10/12/14/21/34/35 figures, the tables and the GIF (`52`).
- **P3 for unsurveyed pixels:** this needs FE levels everywhere. Proposal: ecoregion-mean site FE + ecoregion × month, and year effect = mean (as `44`). Caption states this.
- **Bleaching thresholds** (10/20%) stay thresholds on modelled bleaching.

**Checkpoint 4:** final forecast figures.

---

## Decisions (2026-10-29, user)
1. GBR transects and RHIS join the new baseline together with the aerial surveys.
2. Aerial data outside the GBR are processed and validated exactly as the GBR aerial data (1b, 1c).
3. The current Coracle-only baseline is kept as a named comparison variant (`model_outputs/coracle_v1/`).
4. Survey exclusions (option a): targeted, documented exclusions only (Tanzania Jul-Nov 2024 post-peak mortality, Madagascar 2016 protocol; GBR Keppel post-peak rounds); general post-peak rule (6/9 months) reported as sensitivity (66). Surveys without prior heat are always kept; exclusions never conditioned on the bleaching value.
