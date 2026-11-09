# Targeted searches for additional bleaching survey data (2026-10-30)

> Note (2026-11-09): the addition folders named below (gbr_external, hawaii_external, nwpacific_external, Atlantic_external,
> noaa_crw_external, mermaid_topup) are merged into bleaching_additions/ (one pipeline; old -> new script names in its README.md).

Rules (agreed with the user): bleaching **extent** (% of colonies or of coral cover; numeric, not binned); survey date and
coordinates; not already in Coracle or the other additions; **repeat observations** only (same site in > 1 month or
year); peak, not post-peak rounds; openly available (no unpublished data that would scoop the owners).
Since the external review of 2026-10-30 (`review_external_additions.txt`; rules in `additions_utils.py`, decisions in
`data_exclusions.txt` 2.5): post-peak = DHW below half of the 6-month peak (>= 4 DHW), for every survey outside the Coracle
panel; literal copies removed across all sources; cross-programme copies within a database and programme-name variants
handled; McClanahan Kenya same-survey records dropped. Slopes below are from before these fixes (see 67's figure/table).

## Used
| Region | Source | Folder | Effect on the linear slope (%/DHW) |
|---|---|---|---|
| SW Pacific & E Indo-Pacific | Hawaii Coral Bleaching Collaborative 2014/2015/2019 + GCBE3 Hawaii rows (2014-2017) | `hawaii_external/` | 0.10 -> 0.82 |
| NW Pacific | Japan Monitoring Sites 1000 (2003-2017, user download) + GCBE3 (Eakin et al. 2025) | `nwpacific_external/` | -0.02 -> 3.09 |
| Caribbean | NOAA CRW Global Coral Bleaching Database (to 2020) + FRRP DRM colony data 2005-2024 (incl. 2023) | `Atlantic_external/` | 2.17 -> 3.75 |
| other regions | NOAA CRW database (repeat sites only; 636 site-months) | `noaa_crw_external/` | changes < 0.2 |

## Not used (decisions)
- Monitoring Sites 1000 2020-2025 spot data on the Fukui bioRxiv GitHub: unpublished, would scoop the owners (user).
- 2024 Japan Scientific Reports paper: 8 sites, one-off, mostly non-reef temperate communities.
- Temperate Japanese sites > 10 km from a forecast location (no forecast there; distant-cell DHW).

## Scott Reef and Rowley Shoals (EDI edi.952.1, user download 2026-10-30; CC BY-NC-ND)
Not usable for the impact model: the long-term file (reef slope 1994-2017, 3 sites x 5 permanent transects per location) is
coral cover only; bleaching is a single 2016 round per habitat site (Oct 2016 at Scott Reef) in categories (<=10, 11-30,
30-60, 60-90, >90%), without site coordinates. One round per site carries no information with site fixed effects, and the
values are binned. (Scott Reef, NW Australian Shelf, uses the southern Coral Triangle model.)

## Western Indian Ocean search (subagent, 2026-10-30)
- MERMAID is effectively complete in Coracle to March 2026 (779 WIO bleaching events at 634 sites; 18 missing, all
  private). New 2025-26 projects are first-time baselines without repeats; ZIPA Oct-Nov 2024 = the excluded Tanzania surveys.
- Candidates, all on request (collaboration / permission needed): Reef Conservation Mauritius (private MERMAID, near-monthly
  2021-22, no event); Chagos 2015/16 (Head et al. 2019, doi:10.1007/s00338-019-01821-9); Sodwana Bay, South Africa (ORI/SAEON,
  annual since ~2005, 16-17 fixed sites, weighted % of colony surface = partly intensity); Seychelles (SIF Aldabra annual
  2014-2024 at 12 sites, MCSS Ste Anne 2024); Reef Check Maldives 2021-23 and Reef Check Reunion 2024-25 (post-2020 export).
- Public but unusable: Chagos 2024 report (one round per site); CORDIO dashboard and Gudka et al. 2019 (categories);
  McClanahan Dryad (no dates); Muir et al. Dryad (no dates/coordinates); CoralWatch (colour scores); NCEI presence/absence.

## SW Pacific & E Indo-Pacific search (subagent, 2026-10-30)
- MERMAID Fiji 2025-26 (public "2023-on Fiji GCRMN sites"): ~10 new surveys incl. the 2026 event (Beqa Lawaki 81%), some
  repeats of 2022/2023 sites; other Pacific countries have no MERMAID bleaching surveys.
- Moorea: Burgess & Edmunds 2019 Pocillopora quadrats (BCO-DMO 856391, CC-BY, March and May 2019, 2 sites); MCR LTER EDI
  packages knb-lter-mcr.5024 (2016 outer reef, Apr/May/Aug), 5041 (2019 fore reef), 5033/BCO-DMO 770442 (2016 lagoon,
  one-off), 5050, 2014 (could not be read without login; check whether 2016 and 2019 fore-reef sites match).
- American Samoa: only NOAA NCRMP (stratified random sites, new each round; usable only if aggregated, breaks the repeat rule).
- On request: CRIOBE SNO CORAIL / Polynesia Mana (2019, 2024); Palmyra photoquadrats; Kiritimati (Baum lab, unpublished).
- Overlap: Hawaii DAR West Hawaii 2019 (NCEI 0246386) probably in HCBC 2019.
