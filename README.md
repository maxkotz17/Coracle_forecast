# Coracle_forecast

Seasonal forecasts of coral reef heat stress (degree heating weeks, DHW) and heat-driven bleaching for the 2026/27 El Niño, with the
contribution of human-caused warming (forecast attribution). Bias-adjusted SEAS5 sea-surface temperature forecasts at all 74,338
coral reef locations (5 km), the bleaching impact models of the Coracle attribution project (`../Coracle`, Kotz et al. 2026), and
counterfactual forecasts without current global warming. Products cover the 44,022 locations of the five forecast provinces with mapped Coral/Algae habitat; severe
bleaching (≥ 30%) is forecast in four of them (not in the NW Pacific). Percentages are of the reef area of all five provinces.

`CLAUDE.md` is the detailed project log (every script, decision and result). This file is the map.

## Layout

| Where | What |
|---|---|
| `NN_name.py` / `.R` (top level) | The current workflow, numbered roughly in the order they were written (not run order; see below) |
| `coracle_utils.py`, `impact.py`, `skilltests.py`, `skillplots.py`, `figstyle.py`, `mapstyle.py`, `sigmoid_fit.R` | Shared modules: paths and settings (incl. `LATEST_INIT`), impact-model application, plotting helpers |
| `submission_scripts/` | Drivers (below) and SLURM wrappers for the HPC |
| `press/` | Press figures, the data behind them and the script that plots them (see `press/README.md`) |
| `legacy/` | Superseded scripts kept for reference (see `legacy/README.md`); not part of the workflow |
| `data/`, `model_outputs/`, `figs/`, `tables/` | Inputs and outputs (not in git, except a few small tables) |

Scripts run from the repository root. Code is edited locally and pushed to the HPC (`git push hpc main && git push origin main`);
everything that reads the forecast data (`/esarchive/Coracle/...`) runs on the HPC (BSC nord4, SLURM), the rest locally.

## Workflow

| Stage | Scripts | Driver |
|---|---|---|
| **0 Setup (once)** | 01 sites → forecast cells, 02 / 09_calc_ERA5_GMT / 09b warming level (ΔGMT), 15 / 16 / 70 location table and coral reef provinces, 63 province definitions, 17 observed daily hotspots, 18 warming slopes per location, 04 observed days before each forecast | `run_09_ERA5_GMT.sh`, `run_17_extract_pixels.sh`, `run_18_slopes_pixels.sh` |
| **1 Impact model** (after a Coracle update) | 109 Coracle's models refitted here (+ leave-one-year-out fits), 105 past-only fits | `run_impact_model.sh` (runs 1-4 for the new model) |
| **2 Hindcast validation** | HPC: 22 / 57 (observed DHW, member counts), 76 (DHW skill, leave-out and past-only), 79 (DHW k), 26 / 71 / 103 (DHW at the bleaching surveys). Local: 47 / 41 (bleaching probabilities, tuned k), 75 (leave-out), 106 (past-only), 80 / 87 (fixed effects) | `run_l5yo.sh`, `run_expanding_window.sh` (HPC), then `run_validation.sh` |
| **3 Forecast, per initialisation** | HPC: 05 forecast and counterfactual DHW, 19 per-location metrics and regional time series, 20 exceedance curves, 22 / 88 observed DHW, 99 observed 2026 extent, 57 / 98 Figure 1a series | `run_new_init.sh <init>` |
| **4 Paper figures and tables** | Figure 1: 108 (past-only and leave-out versions) · Figure 2: 97 (`bleaching high paper`; ≥ 10% version `bleaching paper`) · Figure 3: 92 · Figure 4: 93 `ts` (+ functions of 21) · SI: 78, 94 (skill), 91 (past El Niños), 48-51 (Western Indian Ocean diagnostics) · tables 83 (forecast exposure), 110 (reef area at > 50% / > 33% chance and tuned k), 111 (FAFR), 78 (skill), 86 and 74 (provinces, data sources) | `run_validation.sh` (Figure 1, skill SI), `run_new_init.sh` (Figures 2-4, SI 9-10, tables 83, 110 and 111) |
| **5 Press figures** | 100_press_data.py (all plotted numbers as csv / geojson), press/100_plot_press_figure.py (all figures, from those files only) | `run_new_init.sh` |
| **6 Additional views** (not in the paper yet) | 09, 12, 21, 35, 52, 61 / 62, 85, 89 / 91 figures, 95, 97 variants | `run_additional_diagnostics.sh <init>` |

## Adding a new initialisation (monthly)

1. Download the daily CoralTemp hotspots on the internet login node (see `run_new_init.sh`), set `LATEST_INIT` in `coracle_utils.py`,
   commit and push to both remotes.
2. `nohup bash submission_scripts/run_new_init.sh <YYYY-MM> > logs_v2/init_<YYYY-MM>/driver.log 2>&1 &` (HPC jobs, outputs copied back,
   paper and press figures; `--local` redoes the figures only).
3. Optionally `run_additional_diagnostics.sh <YYYY-MM>`.

## Press figures (data for the press team)

`press/` (guide in `press/README.md`): the plotting script `100_plot_press_figure.py` and, per forecast month, `press/<init>/`:
- `data/` all numbers drawn in the press figures, with a `README.txt`: time series and headline numbers per rule
  (`timeseries_<rule>.csv`, `headline_<rule>.csv`), forecast likelihood map (`map_forecast_likelihood.csv`), Caribbean likelihood map
  from the observed heat stress of May-October 2026 (`map_caribbean_likelihood_observed2026.csv`), province outlines (`coral_region_outlines.geojson`).
- `figures/` all figure elements (.svg with editable text, .png previews). Time series and composites come in two versions: "at risk" alone (tuned k,
  the main product of the paper; data files `_kn`) and, suffix `_high_risk`, "at risk" (solid) together with "at high risk" (dashed; at least 50% of
  the forecast realisations reach severe bleaching; data files `_p50`). Maps show the likelihood and are the same for both.

Terms: severe bleaching = heat-driven bleaching of at least 30% of coral colonies; percentages are of coral reef area (Allen Coral Atlas);
"without warming" = the forecast with the local warming associated with current global warming removed.
