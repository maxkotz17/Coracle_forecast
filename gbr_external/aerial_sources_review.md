# Aerial / remote reef-scale bleaching-extent sources: review (Stage 1a)

Date: 2026-10-29. Scope: aerial, airborne, drone or satellite surveys of reef bleaching extent that could be processed
like the GBR aerial scores (category → Eakin mid-point, one observation per reef-month, site = reef). Site fixed effects
need ≥ 2 surveys of the same reef in different months/years, so single-event data add almost nothing to the FE model.

## Summary

- **Outside the GBR there is, in effect, nothing reef-level, public and repeated.** The only new open reef-level aerial
  dataset is **Western Australia 2025** (AIMS/DBCA): 299 aerial rows, one event, no reef surveyed twice, so it does not
  inform a site-FE model. It is downloaded but not recommended for the FE panel (see below).
- **GCBE3 (Eakin et al. 2026) aerial records are all GBR + Torres Strait, 2016-2017**: 1,970 rows, plus 1 Ningaloo row
  (April 2015, score 0) whose comment refers to vessel patrols. They duplicate the JCU 2016 (1,156) and 2017 (742) scores
  and the AIMS 2017 aerial layer (71) we already hold. No Caribbean, Indian Ocean or Pacific aerial rows.
- **GCBD (BCO-DMO)**: the only aerial records are the Berkelmans 1998/2002 GBR scores, under `Data_Source` Donner
  (coded 5.5/30.5/75). Other Donner rows are ReefBase in-water reports. **Coracle extravars**: no aerial-type text in any
  column; the GBR aerial reefs are not in it (03 found no literal duplicates).
- **GBR completeness**: we hold the most complete public versions for 1998 (658 reef-rows), 2002 (641), 2016 (1,156,
  JCU/Nature), 2017 (742 JCU + 71 AIMS) and 2020 (1,036, Hughes et al. 2021). Torres Strait is already included: 275
  reef-rows north of 10.7° S in 2016, 14 in 2017 and 106 in 2020. **No Coral Sea Marine Park reefs** are in any aerial
  year (none within 0.4° of Osprey, Bougainville, Holmes, Flinders, Herald, Willis, Lihou, Marion or Saumarez).
- **GBR 2022 (719 reefs) and 2024 (1,080 reefs, incl. 186 scored Torres Strait reefs)** were flown by AIMS/GBRMPA.
  Only summary reports are public. The AIMS ArcGIS collection service (`AIMSBleachingAerialSurveyAppV5`) needs a
  token, and there is no data.gov.au/AODN/eAtlas data record. These are the largest gains available, but only by
  **request to AIMS/GBRMPA** (N. Cantin, AIMS; J. Stella, GBRMPA).
- **Flag on the 2020 scale (not confirmed)**: AIMS/GBRMPA use a 6-class aerial scale (2024 report Table 1 and SOP 11 v3,
  2022): 0 none, 1 = 1-10%, 2 = 11-30%, 3 = 31-60%, 4 = 61-90%, 5 = >90%. The 2020 package has exactly 6 classes (0-5).
  Its binary `bin.score` splits at 3, as for the 0-4 years, so 3 = 30-60% in both scales. The 2020 survey was a joint
  JCU/GBRMPA/AIMS effort, so classes 0-5 very likely follow that scale. The mid-points would then be 4 → 75.5 and 5 → 95,
  not 80.5 for both (current README decision). Worth confirming with the Hughes et al. 2021 authors, and a cheap
  sensitivity to run in 1c.

## Source table

Abbreviations: FE = usable for site fixed effects (repeat surveys of the same reef); "in DB" = already in GCBD / GCBE3 /
Coracle.

| # | Source | Region | Years (months) | Platform, altitude | Scale (% ranges) | Unit | N | Repeats (FE) | Availability, licence, DOI | In DB | Status |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | Berkelmans et al. 2004 / AIMS MTSRF 1.1.5 | GBR (+1 TS reef) | 1998 (Mar-Apr), 2002 (Mar) | light aircraft / helicopter, ~150-160 m | 5-pt reversed; converted to 0-4: <1, 1-10, 10-30, 30-60, >60 | whole reef (centroid, 0.01°) | 658 + 641 | yes (with 2016-2020) | open, eAtlas `2a17791d...`, CC BY 3.0 AU | GCBD (Donner) | **held** (`berkelmans_aerial_1998_2002`) |
| 2 | Hughes et al. 2017 Nature / 2018 NCC (JCU, ARC CoE) | GBR + Torres Strait | 2016 (Mar-Apr), 2017 (Mar-Apr) | light aircraft + helicopter, ~150 m, 2-4 observers | 0-4: <1, 1-10, 10-30, 30-60, >60 | whole reef (GBRMPA reef ID) | 1,156 + 742 | yes | open, JCU Research Data doi:10.4225/28/5a725ee7548a7, doi:10.25903/5beb6e4173f88, CC BY-NC | GCBE3 (same rows) | **held** |
| 3 | AIMS aerial 2017 (NESP TWQ 5.7, Cantin) | GBR | 2017 (Mar) | aircraft | 0-4 | reef | 71 | yes | open, eAtlas `2805dd6c...` | GCBE3 (`AIMS_GBRMPA`) | **held** |
| 4 | Hughes et al. 2021 Curr Biol (JCU/GBRMPA/AIMS) | GBR + Torres Strait | 2020 (Mar) | aircraft / helicopter | 0-5 in data (see flag above) | reef | 1,036 | yes | open, Mendeley doi:10.17632/tncdys47mh.3, CC BY 4.0 | no | **held** |
| 5 | AIMS/GBRMPA aerial 2022 | GBR (+TS?) | 2022 (Mar) | helicopter + fixed wing | 6-class (0, 1-10, 11-30, 31-60, 61-90, >90) | reef / reef sections | 719 reefs | yes | **report summaries only**; reef-level data not public (ArcGIS service token-protected) | no | request from AIMS/GBRMPA |
| 6 | AIMS/GBRMPA aerial 2024 (Cantin, James, Stella 2024) | GBR + Torres Strait | 2024 (23 Feb-27 Mar) | helicopter + fixed wing, low altitude, reef flat / upper slope < 6 m | 6-class as above | "each area of a reef" (sections) → reef | 1,080 flown, 1,001 scored (815 GBRMP + 186 TS) | yes | **report only** (PDF, doi:10.25845/GSQ2-X012; held); no reef-level data | no | request from AIMS/GBRMPA |
| 7 | WA 2025 compilation (AIMS + DBCA, "Extreme heat stress and coral bleaching on Australia's west coast in 2025") | WA: Ningaloo/Exmouth, Pilbara, E & W Kimberley | 2025 (aerial: Feb 7, Mar 170, Apr 122) | DBCA aerial images/videos (281) + Bleaching App (18); altitude not given | 0, 1-10, 10-30, 30-60, **60-80, >80** (some rows 61-90, >90); `Impact_Score` 0-6 | site / reef point (136 locations, 58 named reefs), habitat (flat/crest/slope) | 299 aerial (+272 in-water rows) | **no** (no location or reef surveyed in 2 months; single event) | open, AIMS metadata `0b4ab989-aceb-4782-921a-f9ebe55c4600`, xlsx, **CC BY-NC-SA 3.0 AU** | no (2025, after GCBD/GCBE3/Coracle) | **downloaded** (`aims_wa_bleaching_2025`) |
| 8 | GCBE3 aerial rows (Eakin et al. 2026) | GBR + TS (+1 Ningaloo) | 2015-2017 | as #2/#3 | GCBE3 codes + Eakin mid-points | reef | 1,971 | - | open (Nat Commun SI) | = #2, #3 | held; duplicates only |
| 9 | Ningaloo winter bleaching 2006 (DBCA) | WA Ningaloo | 2006 (Jul) | aircraft | qualitative | reef length | report | no | metadata only (data.gov.au `a0d7eec7`) | no | negative (cold bleaching, no data) |
| 10 | Coral Sea Marine Park (JCU Hoey et al. reports 2018-2025) | Coral Sea | 2020-2025 (Feb-Mar) | **in-water** (no aerial) | % colonies | transects | 11-15 reefs/yr | yes | reports only (Parks Australia) | no | not aerial; possible in-water addition by request |
| 11 | Kimberley 2016 (Le Nohaïc et al. 2017 Sci Rep) | WA Kimberley | 2016 | **in-water** photo-quadrats | % colonies | site | few sites | yes (Jan/Apr/Oct) | PANGAEA (follow-up) | no | not aerial |
| 12 | Hawaii: Asner et al. 2020/2022 PNAS (GAO airborne spectroscopy) | Main Hawaiian Is. | Jan 2019, Jan 2020 | aircraft, imaging spectroscopy | live coral cover (pixel) | 2 m pixels | archipelago | 2 dates | live-cover map Zenodo doi:10.5281/zenodo.4292660 | no | negative: maps **live-cover loss (mortality)**, not bleaching extent |
| 13 | Hawaii: Levy et al. 2018 Coral Reefs (sUAS) | Kāneʻohe Bay | 2015 (Aug-Oct) | low-altitude drone | bleached / pale / healthy pixels | 4 patch reefs (~60,000 m²) | 4 | no | paper / thesis | no | negative (4 reefs, no data) |
| 14 | Florida Keys 2023: NASA/UM fluid lensing (Chirayath), Ayad et al. 2025 (PlanetScope) | Florida Keys | 2023 (May, Jul-Aug) | drone ~30 m; satellite 3 m | bleached area (pixel) | 2 reefs (Horseshoe, Cheeca Rocks) | 2 | pre/post | papers; imagery not packaged as reef scores | no | negative |
| 15 | NOAA NCRMP / FRRP DRM / Mote BleachWatch / AGRRA bleaching tracker | Florida, PR, USVI, Caribbean | 2005-2024 | **in-water** | % colonies | site | many | partly | FRRP in GCBD; NCRMP via NCEI | FRRP, AGRRA in GCBD | not aerial; no NOAA aerial bleaching programme found |
| 16 | Allen Coral Atlas bleaching monitoring (ASU/Planet) | global | 2019-2023 (biweekly) | PlanetScope satellite | Low / Moderate / Severe brightness anomaly | pixel (~5 m) | global | yes | viewer; no documented reef-level time series download or validation | no | negative for now (method, scale and validation unpublished) |
| 17 | Sentinel-2 / Planet case studies (Xu et al. 2021 Lizard Is.; Egypt Wadi El-Gemal 2020; Sen2Coral) | GBR, Red Sea | 2016-2020 | satellite 3-10 m | bleached / not (pixel) | 1 site each | 1 | - | papers | no | negative |
| 18 | Lizard Island 2024 drone (Coral Reefs 2025) | GBR | 2024 | drone orthomosaics | % bleached / dead in 10×10 m quadrats | quadrats | 1 reef | - | paper | no | negative (1 reef, mortality focus) |
| 19 | Japan, Sekisei Lagoon (MOE; Monitoring Site 1000) | Ryukyu | 2016-2018 | **in-water** spot checks; RapidEye mapping (2017 study) | % bleached | ~35-1,000 points | many | yes | MOE reports | Kumagai records in GCBD | not aerial |
| 20 | New Caledonia 2016 (IRD), Maldives 2016 (IUCN/MRC), Chagos, Seychelles, Red Sea (KAUST), Kiribati, French Polynesia, Lord Howe 2010 | various | 2010-2024 | **in-water** | % colonies | site | - | some | papers/reports | partly (Reef Check, McClanahan) | searched: no aerial reef-level surveys found |
| 21 | Hughes et al. 2018 Science (global bleaching history) | 100 locations | 1980-2016 | mixed | severe / moderate / none | **location** (not reef) | 100 locations | yes | open (paper SI) | - | negative (location scale, too coarse) |
| 22 | Mesoamerican Reef / Belize NCRMN 2023, Bahamas, Bermuda | Caribbean | 2023-24 | **in-water** | % colonies | site | - | - | reports; Turneffe Dryad doi:10.5061/dryad.c866t1gcn | AGRRA partly | searched: no aerial |

## Recommendation

1. **Do not add non-GBR aerial data to the FE panel now.** The only open candidate (WA 2025) has no repeat surveys, so it
   contributes nothing to the site-FE fit. It also uses a different upper scale (60-80 / >80, and sometimes 61-90 / >90)
   and scores habitat zones (flat / crest / slope) rather than whole reefs. Keep it for (a) the aerial-vs-in-water
   calibration in 1c (the same file holds 272 in-water rows from the same event, several near the aerial points), and
   (b) out-of-sample validation (DHW → predicted bleaching, ROC) once CoralTemp 2025 DHW is extracted. If it is ever
   used, apply the GBR rules: categories → mid-points (60-80 → 70.5, >80 → 90.5 by the same convention), one observation
   per location-month, and only literal Coracle duplicates dropped. Licence: CC BY-NC-SA (non-commercial, share-alike).
2. **Ask AIMS/GBRMPA for the 2022 and 2024 reef-level aerial scores** (and confirm the 2020 class definitions). They
   add about 1,700 reef-years at reefs we already have in 1998-2020, so they directly strengthen the site FE. They also
   add Torres Strait repeats and two non-El Niño-dominant years. Process them exactly as the existing aerial data, using
   the 6-class scale.
3. **Check the 2020 0-5 mapping** (see the flag in the summary). Use 4 → 75.5 and 5 → 95 as a sensitivity in 1c / 2a,
   since a linear model in % is sensitive to the top mid-point.
4. Coral Sea: no aerial data exist. The JCU in-water series (2020-2025, 11-15 reefs, repeated) is reports-only, so a data
   request to A. Hoey would be needed. It would be an in-water addition, not aerial.

## Search coverage

Catalogues queried directly (APIs): data.gov.au CKAN (`aerial bleaching`, `aerial survey coral`, `bleaching survey 2020`,
`bleaching 2022`, `bleaching 2024`, `coral bleaching Torres`, `Coral Sea bleaching`, `Kimberley bleaching`, `Ningaloo
bleaching`, `Scott Reef bleaching`), AODN GeoNetwork (`aerial bleaching`; found the WA 2025 record), Research Data
Australia, ArcGIS Online (`aerial bleaching`: AIMS aerial survey app/map, restricted; student copies of the 2016 JCU data).

Web searches covered:
- GBR aerial 2020, 2022 and 2024 data (eAtlas, AIMS, GBRMPA, JCU), Torres Strait aerial, and Coral Sea aerial and Hoey reports.
- Western Australia: Kimberley 2016, Ningaloo and Scott Reef.
- Florida Keys 2023 aerial and drone; NOAA aerial for PR/USVI/FL; Mesoamerican Reef, Belize, Bahamas and Bermuda.
- Drone / UAV bleaching in the Caribbean; Hawaii (GAO airborne spectroscopy 2019; sUAS Kāneʻohe 2015; DAR 2014).
- New Caledonia 2016; Maldives, Chagos and Seychelles 2016; Red Sea (drone/satellite).
- Japan: Sekisei Lagoon (MOE).
- Allen Coral Atlas bleaching monitoring; Sentinel-2 / PlanetScope bleaching detection.

Local checks:
- GCBE3: `SURVEY_TYPE` gives 1,971 "Aerial survey" rows. A regex over all columns for aerial, aircraft, airborne,
  drone, UAV, flight and satellite added only in-situ rows that mention satellite DHW (Heron et al. 2016, CNMI).
- GCBD: `Data_Source` values.
- Coracle extravars: regex over all text columns.
- `gbr_bleaching_harmonised.csv`: aerial rows by year, Torres Strait and Coral Sea boxes.
- Hughes 2021 package: score distributions per year.

Not checked:
- AIMS SOP 11 v3 full text (the download timed out). The 6-class scale is taken from the 2024 report.
- Japanese-language MOE reports.
- Pay-walled full texts.
