# Press figures and data

| Where | What |
|---|---|
| `100_plot_press_figure.py` | Makes every figure (except `heat_stress_timeseries`) in `<forecast month>/figures/`, using only the files in `<forecast month>/data/` |
| `101_plot_heat_stress_figure.py` | Makes `heat_stress_timeseries` (press version of the paper's Figure 1a) from `<forecast month>/data/heat_stress_timeseries.csv` |
| `2026-11/data/` | The numbers behind the figures (November 2026 forecast); every file is described in its `README.txt` |
| `2026-11/figures/` | The figures: `.svg` (editable text) and `.png` |

To make the figures again (from any folder; needs Python with numpy, pandas, matplotlib, cartopy and shapely, and internet the first time for
the coastlines):

    python press/100_plot_press_figure.py            # latest forecast month
    python press/100_plot_press_figure.py 2026-11    # a given forecast month
    python press/101_plot_heat_stress_figure.py      # the heat stress time series since 2015 (same arguments)

| Figure | Shows | Data files |
|---|---|---|
| `composite` | Indo-Pacific map with the time series of its three regions | those of the next two rows |
| `map_indopacific` | Chance (likelihood, %) of severe bleaching, December 2026 - May 2027 (forecast) | `map_forecast_likelihood.csv` |
| `timeseries_<region>`, `timeseries_legend` | % of reefs at risk of severe bleaching per month, with and without global warming | `timeseries_kn.csv`, `headline_kn.csv` |
| `heat_stress_timeseries` (made by `101_plot_heat_stress_figure.py`) | % of reefs exposed to heat stress (DHW of at least 4 °C-weeks) since 2015: observed, hindcasts (past forecasts, grey) and the forecast | `heat_stress_timeseries.csv` |
| `map_caribbean_likelihood_observed2026` | Chance (likelihood, %) of severe bleaching, May - October 2026 (from observed heat stress) | `map_caribbean_likelihood_observed2026.csv` |

- `_high_risk` in a figure name: "at risk" (solid lines) and "at high risk" (dashed lines) together; adds `timeseries_p50.csv` and `headline_p50.csv`.
- `_without_warming` in a map name: the same map without current global warming (column `likelihood_without_warming_pct` of the same data file, next
  to `likelihood_pct`), with the same colours and scale. In a few cells (e.g. SW Madagascar, Gulf of Carpentaria) it is slightly higher than with warming,
  because the estimated local temperature trend there is weak or negative in the season that matters.
- `_outlines` in a figure name: with the outlines of the regions (`coral_region_outlines.geojson`).
- At risk (`_kn` files) = the main forecast product, with a threshold tuned so that the number of severe bleaching events predicted for past
  years matches the number observed. At high risk (`_p50` files) = at least a 50% chance of severe bleaching.
- Severe bleaching = at least 30% of corals bleached by heat stress. Percentages are of coral reef area.
- `timeseries_Caribbean` is the Tropical Atlantic.

The data files are written by `100_press_data.py` in the main folder, which needs the full forecast output (not on GitHub).
