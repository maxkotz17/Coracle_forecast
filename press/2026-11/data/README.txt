Data of the press figures, initialisation 2026-11 (v2_mixed), written by 100_press_data.py.
All percentages are % of coral reef area (Allen Coral Atlas Coral/Algae area). Severe bleaching = heat-driven bleaching of at least 30%
of coral colonies. Heat stress = Degree Heating Weeks (DHW) of at least 4 degC-weeks.
'Without warming' = the same forecast with the local sea-surface warming associated with current global warming removed.
Months are the first day of each calendar month. Rules: p50 = at high risk: at least 50% of realisations reach severe bleaching; kn = at risk: tuned k (main product, frequency bias 1 in the hindcasts).

Press-figure data (user 2026-12-02): every number drawn in the press figures, as plain files for the press team's graphic designer,
written once per initialisation to press/<init>/data/ (press/100_plot_press_figure.py plots from these files only):
 timeseries_<rule>.csv    one row per province x month x series: % of coral reef area with severe bleaching (heat-driven bleaching
                          >= 30% of colonies) under forecast rule <rule>; series = observed, observed_without_warming (Aug-Oct 2026,
                          Tropical Atlantic May-Oct 2026; 99), forecast, forecast_without_warming (latest initialisation, lead months 1-7, 19's region time series)
 headline_<rule>.csv      per province: peak % of reef area of the forecast and of the forecast without warming ("Up to X% of reefs
                          (Y% without warming)"); Tropical Atlantic: also the % of reef area at risk at ANY time in May-October 2026 from
                          observed heat stress, with and without warming (112), which is the header of its time series
 map_forecast_likelihood.csv   0.25 deg cells: likelihood (%) of severe bleaching at any time in lead months 2-7 = median over the
                          cell's reef locations of the fraction of the 1000 realisations (51 members x warming-slope samples x impact-model
                          parameter draws) reaching 30% (19's P_Bleaching30_fact); the same for both rules
                          Western Indian Ocean, Coral Triangle and GBR only (Tropical Atlantic: next file).
                          likelihood_pct = the forecast; likelihood_without_warming_pct = the same forecast without current global warming
 map_caribbean_likelihood_observed2026.csv   0.25 deg cells of the Caribbean: likelihood (%) of severe bleaching at any time in May-October
                          2026 given the OBSERVED heat stress (not a forecast) = median over the cell's reef locations of the fraction of
                          the 1000 impact-model parameter draws reaching 30% at the peak observed monthly DHW (peak_dhw, 88).
                          likelihood_pct = with the observed heat stress; likelihood_without_warming_pct = with current global warming
                          removed from the observed temperatures (1000 parameter draws x warming-slope samples, 112)
 heat_stress_timeseries.csv   (user 2026-12-09, press version of Figure 1a) % of coral reef area exposed to heat stress (DHW >= 4 degC-weeks) per month
                          since January 2015 (98, five forecast provinces, 50% of members 0-24); series = observed (CoralTemp), hindcast (every
                          earlier initialisation, lead months 1-7, only target months up to the last observed month) and forecast (latest
                          initialisation, lead months 1-7); initialisation / lead_month empty for observed. Plotted by press/101_plot_heat_stress_figure.py
 coral_region_outlines.geojson   smoothed outlines of the coral reef provinces (lon / lat): Western Indian Ocean, Coral Triangle (minus its
                          neighbours), GBR (2 deg buffer, 6 deg closing of all reef locations) and Caribbean (map box only, 0.6 / 1.5 deg)
 README.txt               this description
Rules (user 2026-12-02: both versions stored and plotted the same way): p50 = a reef location counts as severely bleached when >= 50%
of the realisations reach 30% (conservative lower bound); kn = when the fraction reaches the k tuned per province and lead month to a
frequency bias of 1 in the hindcasts (the main product of the paper, Figure 2). Observed series use
the same rule on observed DHW (lead-0 k for kn).
Update 2026-12-06 (user): only reef cells with Coral/Algae habitat (Allen Coral Atlas) are shown; no NW Pacific (its bleaching model does not reach 30%, so there is no
severe-bleaching forecast there). File names unchanged: suffix kn = the tuned k (now simply the k tuned at 30%, rule "k" of 19 / 99).
Update 2026-12-08 (user): Caribbean map = likelihood of severe bleaching from the observed DHW of May-October 2026; the central estimate of % bleached and the
Caribbean part of the forecast likelihood map were dropped. "At risk of severe bleaching" = tuned k (kn) in every province, observed or forecast.
Figures in ../figures/: "at risk" = kn (solid lines), "at high risk" = p50 (dashed lines, only in the files with suffix _high_risk).
