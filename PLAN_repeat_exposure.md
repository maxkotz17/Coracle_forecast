# Repeat exposure / legacy of prior heat: planned test (not started)

Idea discussed 2026-11-18, parked by the user. Motivation and a proposed design for checking whether our bleaching
predictions over-forecast at reefs that had severe heat in the previous 1-3 years, and what that means for the 2026/27
El Niño forecast.

## Motivation
- Rolling past-only validation (106, `model_outputs/past_only/bleaching_rolling_surveys.parquet`): Florida 2024 = 2 events
  (heat-driven bleaching >= 30%) of 314 surveys, yet the model called ~56% of surveys yes even with observed DHW (lead 0), mean
  prediction 19% vs observed heat-driven 0.5% (median DHW 6.1, 17% of surveys at DHW >= 8). In 2022, a smaller heat year
  (DHW 4.6), observed bleaching was higher (16%).
- 2023 Florida (294 of 299 Caribbean test surveys, 261 of 263 events) is saturated: bias 1.07-1.12 is close to the
  all-yes ceiling 299/263 = 1.14, so it is no evidence of calibration.
- Florida data (FRRP DRM colony data, `bleaching_additions/data/atlantic/raw/FRRP_TRANSECT_1_2_EXPORT.csv`; July-November
  surveys): % bleached = (BL + PB colonies) / recorded colonies, pale excluded. DRM records colonies with live tissue only
  (fully dead colonies 0-0.9% of records), so dead coral is not counted as unbleached; it drops out of the denominator.
  Colonies per site visit ~61 (2019-2022), 74 (2023), 46 (2024; about 38% fewer than 2023; random sites each year, so not a
  same-site comparison); Porites astreoides 22% -> 16% of colonies, Siderastrea siderea 35% -> 41%; % bleached 64% (2023) ->
  5.7% (2024), % pale 13% -> 19%.
- Interpretation (user): a shift towards more heat-tolerant surviving corals made the 2024 surveys record much less bleaching,
  but from an impact perspective this is a legacy of prior heat (mortality of the susceptible corals), not resilience.
  Our impact models have no memory of prior heat, so they assume the same response every year.
- Other event-year frequency biases (past-only rolling, bleaching >= 30%): GBR 2020 1.4-1.9 at leads 0-4 (already at lead 0,
  so impact model / k, not DHW); WIO 2024 1.5 and Coral Triangle 2024 1.4 (few events). Pooled over the event years 2017,
  2020 and 2023, bias 1.39 (lead 1), 0.92 (lead 4), 0.63 (lead 7): short-lead over-calling, partly offset at long leads by the
  DHW forecast under-calling early-year heat. Past-only DHW >= 4 bias in the 2024 event at leads 4-7: CT 1.31-1.63,
  WIO 1.26-1.34, GBR 1.17-1.50.

## Question
Do our predictions over-forecast bleaching at reefs that had severe heat in the previous 1-3 years? If so, how much, and does it
matter for 2026/27 (many forecast locations had severe heat in 2023-2025)?

## Data
- All ~24,500 v2 validation surveys (26 v2, 1986-2024), five forecast provinces; target = observed heat-driven bleaching
  >= 30% (`impact.heat_driven_obs`, as the main validation); 10% as a second threshold.
- Prior heat per survey: maximum observed monthly DHW (CoralTemp, 22's `obs_dhw_monthly_part*.nc`) at its forecast location
  in the window 6 to 36 months before the survey month. Leaving out the last 6 months keeps the current event's own heat out
  (mirrors the 6-month post-peak rule). Sensitivity: 12-month gap.
- Classes: none (< 4), moderate (4-8), severe (>= 8); also years since the last severe event (1, 2, 3+).

## Analysis A: is the forecast biased after prior heat? (what matters for the product)
- Existing leave-one-year-out predictions (47 / 75, `model_outputs/v2_mixed/[t30/]survey_prob.parquet`) at lead 0 (observed
  DHW: impact model and k only) and leads 1-7 (forecast as issued); also the rolling past-only predictions for 2017-2024.
- Frequency bias, hit rate, false alarm rate and mean error (predicted minus observed heat-driven bleaching) by prior-heat
  class, WITHIN current-heat bins (current DHW < 4, 4-8, >= 8), because hot places tend to be hot again.
- Expected if the effect is real: at the same current DHW, bias ~1 after no prior heat, clearly > 1 after severe prior heat.

## Analysis B: does the dose-response change after prior heat?
- Refit the province impact models (53 / 105 forms, same fixed effects Site_ID + Date_Year + Ecoregion_Name^Date_Month) with
  an extra DHW x prior-severe-heat interaction. Site fixed effects absorb permanent differences, so the interaction asks
  whether the same reef responds more weakly to the same DHW within ~2 years of a severe event.
- Consistent negative interaction across provinces = clearest evidence; gives an effect size (e.g. "bleaching per DHW is X%
  lower within two years of a severe event").

## Caveats
- Few independent repeat-event pairs: GBR 2016 -> 2017 and 2016/17 -> 2020, Florida 2023 -> 2024, Caribbean 2005 -> 2010,
  perhaps WIO 2016 -> 2020/2024. Significance by resampling whole years / events (memory: significance only where
  calibratable), not individual surveys; the effect may be identifiable in only one or two provinces.
- Mortality vs acclimatisation cannot be separated; both lower the % of surviving coral that bleaches. Impact
  interpretation: the forecast describes bleaching of the corals the model assumes are present, which after mass mortality
  overstates what is left to bleach.
- Survey selection: programmes may revisit damaged reefs or change protocols after big events; check by source (FRRP).
- Recording conventions differ between sources (e.g. MERMAID's separate dead category); not checked systematically, so
  claim the "dead drop out" mechanism only for Florida / FRRP.
- The Coracle panel has no general post-peak exclusion; the 6-month gap should mostly separate prior events from the tail
  of the current one (check with 12 months).

## Use for 2026/27
- Same prior-heat measure (max observed DHW mid-2023 to the forecast initialisation) for all 74,338 forecast locations;
  report the forecast exposure (83-style) split by prior-heat class.
- If A and B show a clear effect: state it as a caveat, flag those locations (hollow markers on maps, per our convention for
  caveats), possibly a sensitivity forecast applying the estimated reduction at severely pre-heated locations. Not a change
  of the main product (effect estimated from few events).

## Steps and cost
1. HPC (~10-15 min job): prior max DHW for every survey and every forecast location from 22's observed monthly DHW.
2. Local script (108): analysis A from the existing prediction files; analysis B as an R refit like 105 (minutes).
3. Outputs: SI table / figure (bias by prior-heat class within current-heat bins, per province), 2026/27 exposure split.
