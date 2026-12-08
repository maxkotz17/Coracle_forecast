#!/bin/bash
# Re-run everything that depends on the bleaching data and impact model after an update in the Coracle attribution project (../Coracle,
# the fixed source of both since 2026-11-30; restructured 2026-12-02 from the steps of that switch). DHW forecasts and DHW validation
# are not affected and not rerun.
# 1 local: 109 refits Coracle's models here (stops unless they equal Coracle's params_full / vcov files; copies Coracle's benchmark panel
#   and excluded_surveys.csv to data/) and adds the LOYO fits and fixed effects; panel, exclusions and model files copied to the HPC
# 2 HPC: 26 coracle (validation sample = the panel; forecast DHW at the surveys) -> 71 (all-years survey DHW, climatologies),
#   103 fit=main / l5yo / every expanding-window fit (survey DHW of each bias adjustment); outputs copied to data/bleach_validation/
# 3 local: 105 past-only impact models (pastmix_<Y>), then run_validation.sh (forecast k, both hindcast tests, Figure 1, skill SI;
#   copies the forecast k to the HPC)
# 4 HPC: 19 / 20 for every initialisation since May 2026 (coracle_utils.NINO_INITS), 90 for 2015 and 2023, 99; outputs copied to data/
# 5 local: SI tables 86 (provinces) and 74 (sources); paper and press figures of the latest init (run_new_init.sh --local), then the
#   additional diagnostics (run_additional_diagnostics.sh --local)
# Usage (local): nohup bash submission_scripts/run_impact_model.sh > logs_v2/impact_model/driver.log 2>&1 &
L=logs_v2/impact_model
. "$(dirname "$0")/driver_utils.sh"
INITS=$($PY -c "from coracle_utils import NINO_INITS; print(' '.join(NINO_INITS))")
LATEST=${INITS##* }
BV=$FA/bleach_validation

# 1 impact models
run_or_stop Rscript 109_impact_models_coracle.R
push_hpc data/benchmark_bleaching_panel_v2.csv data/excluded_surveys.csv $HPC_REPO/data
push_hpc model_outputs/$SPEC/params.csv model_outputs/$SPEC/vcov_*.csv model_outputs/$SPEC/fixed_effects.csv.gz \
	model_outputs/$SPEC/ecoregion_region.csv $HPC_REPO/model_outputs/$SPEC

# 2 survey DHW of the validation sample (HPC)
J26=$(py s26 01:00:00 8 - 26_survey_forecast_dhw.py coracle)
A="$J26 $(py s71 01:00:00 8 $J26 71_survey_dhw_allyears.py)"
FITS=$(ssh -o BatchMode=yes nord4 "ls /esarchive/Coracle/forecast_sst/expanding_window/dhw/" | sed -n 's/^fit_2002-//p')
for f in main l5yo $FITS; do A="$A $(py s103_$f 00:30:00 2 $J26 103_survey_dhw_expanding.py fit=$f)"; done
step "submitted HPC jobs: $A"
wait_ok "$A"
fetch $BV/surveys_v2.csv $BV/survey_forecast_dhw_v2.parquet $BV/survey_clim_dhw_v2.csv $BV/survey_dhw_allyears.npz data/bleach_validation
fetch $BV/l5yo/survey_forecast_dhw_v2.parquet data/bleach_validation/l5yo
fetch "$BV/expanding/survey_forecast_dhw_fit_2002-*.parquet" data/bleach_validation/expanding
#103 fit=main must reproduce 26's product exactly
run_or_stop $PY -c "import pandas as pd; a=pd.read_parquet('data/bleach_validation/survey_forecast_dhw_v2.parquet'); b=pd.read_parquet('data/bleach_validation/expanding/survey_forecast_dhw_main.parquet'); k=['survey','member','lead_month']; a,b=a.sort_values(k).reset_index(drop=True),b.sort_values(k).reset_index(drop=True); assert len(a)==len(b) and (a.dhw-b.dhw).abs().max()<1e-6"

# 3 past-only impact models and validation (local; run_validation.sh copies the forecast k to the HPC)
run_or_stop Rscript 105_past_only_mixed_fits.R
run_or_stop bash submission_scripts/run_validation.sh

# 4 forecast products of every initialisation with the new models and k (HPC)
A=""
for i in $INITS; do
	T=${i}_dGMT2025_coraltemp
	A="$A $(py agg${i:5} 00:40:00 8 - 19_pixels_aggregate.py $T $SPEC) $(py exc${i:5} 00:40:00 8 - 20_exceedance_curves.py $T 2 7 $SPEC)"
done
A="$A $(py ev15 00:30:00 8 - 90_hindcast_event_series.py 2015 $SPEC) $(py ev23 00:30:00 8 - 90_hindcast_event_series.py 2023 $SPEC)"
A="$A $(py ocf 00:30:00 8 - 99_obs_cf_2026.py $SPEC)"
A="$A $(py ocen 00:30:00 8 - 112_obs_central_2026.py Caribbean)"     #Tropical Atlantic May-October 2026, read by 100_press_data.py
step "submitted HPC jobs: $A"
wait_ok "$A"
for i in $INITS; do
	T=${i}_dGMT2025_coraltemp
	fetch $FA/pixel_metrics_${T}_$SPEC.csv $FA/region_timeseries_pixels_${T}_$SPEC.csv $FA/forecast_stats_pixels_${T}_leads2-7_$SPEC.csv \
		$FA/FAFR_curves_pixels_${T}_leads2-7_$SPEC.csv $FA/exceedance_curves_pixels_${T}_leads2-7_$SPEC.csv data
done
fetch $FA/hindcast_event_2015_$SPEC.csv $FA/hindcast_event_2023_$SPEC.csv $FA/obs_cf_2026_$SPEC.csv $FA/obs_central_2026_Caribbean.csv $FA/obs_likelihood_2026_Caribbean.csv data

# 5 tables and figures (local)
run $PY 86_province_mapping_table.py
run $PY 74_benchmark_sources_table.py
run bash submission_scripts/run_new_init.sh $LATEST --local
run bash submission_scripts/run_additional_diagnostics.sh $LATEST --local
step "done ($FAILED steps failed)"
[ $FAILED -eq 0 ]
