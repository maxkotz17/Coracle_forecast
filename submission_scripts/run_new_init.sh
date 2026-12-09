#!/bin/bash
# Add a new forecast initialisation to the 2026/27 El Nino forecast: everything the paper figures / tables and the press figures need
# (restructured 2026-12-02; other views of the same forecasts: run_additional_diagnostics.sh). Hindcast validation is not rerun (target
# months up to HINDCAST_END only; see run_validation.sh).
# Before: download the daily CoralTemp hotspots up to the latest day on the internet login node (bsc400019@n4login0.bsc.es, into
# coracle_utils.CORALTEMP_DAILY_DIR), set coracle_utils.LATEST_INIT, commit and push to both remotes (git push hpc main && git push origin main).
# 1 HPC (chained with SLURM dependencies): 04 new observed days (all reef locations) -> 05 forecast + counterfactual DHW (8 parts) and
#   22 observed monthly DHW (8 parts) -> 19 regional series / per-location metrics and 20 exceedance curves of the init, 88 observed El Nino
#   windows, 99 observed and counterfactual observed 2026 extent; 57 cell counts of the init's year -> 98 (Figure 1a beyond the hindcasts)
# 2 copy the outputs to data/
# 3 local: tables 83, 110 and 111; Figure 3 (92), Figure 4 (93 ts); observed series of 2026 and past El Ninos (89, both rules; needed by 91 / 97); past El Ninos (91 bleaching k / p50,
#   severe and >= 10%); Figure 2 (97 bleaching high paper) and its >= 10% version (97 bleaching paper); press data and figures (100_press_data, 100_plot)
# Usage (local): nohup bash submission_scripts/run_new_init.sh <init YYYY-MM> [--local] > logs_v2/init_<init>/driver.log 2>&1 &
#   --local: skip 1-2 (figures and tables again from the outputs already in data/)
INIT=$1
[ -z "$INIT" ] && { echo "Usage: run_new_init.sh <init YYYY-MM> [--local]"; exit 1; }
L=logs_v2/init_$INIT
. "$(dirname "$0")/driver_utils.sh"
TAG=${INIT}_dGMT2025_coraltemp

if [ "$2" != "--local" ]; then
	# 1. HPC jobs
	X=$(py ext 00:40:00 2 - 04_preinit_obs.py all 2025-11-01 pixels)
	A="$X"; P=""; O=""
	for k in 1 2 3 4 5 6 7 8; do
		j=$(sub fc$k 00:20:00 8 $X submission_scripts/run_forecast_pixels.sh $INIT $k); P="$P:$j"; A="$A $j"
		j=$(py obs$k 00:20:00 8 $X 22_obs_dhw_pixels.py $k); O="$O:$j"; A="$A $j"
	done
	A="$A $(py agg 00:40:00 8 ${P:1} 19_pixels_aggregate.py $TAG $SPEC) $(py exc 00:40:00 8 ${P:1} 20_exceedance_curves.py $TAG 2 7 $SPEC)"
	A="$A $(py nino 00:20:00 2 ${O:1} 88_obs_nino_dhw.py) $(py ocf 00:30:00 8 $X 99_obs_cf_2026.py $SPEC)"
	CC=$(py cc 00:20:00 2 - 57_dhw_cell_counts.py ${INIT:0:4})
	A="$A $CC $(py gpct 00:20:00 4 $CC$O 98_global_extent_series.py)"
	step "submitted HPC jobs: $A"
	wait_ok "$A"
	# 2. Outputs back
	fetch $FA/pixel_metrics_${TAG}_$SPEC.csv $FA/region_timeseries_pixels_${TAG}_$SPEC.csv \
		$FA/forecast_stats_pixels_${TAG}_leads2-7_$SPEC.csv $FA/FAFR_curves_pixels_${TAG}_leads2-7_$SPEC.csv \
		$FA/exceedance_curves_pixels_${TAG}_leads2-7_$SPEC.csv $FA/obs_dhw_nino_windows.parquet $FA/obs_cf_2026_$SPEC.csv data
	fetch $FA/skill/global_extent_by_init.csv data/skill
fi

# 3. Tables and figures of the paper
run $PY 83_forecast_exposure_table.py $INIT $SPEC
run $PY 110_risk_level_table.py $INIT $SPEC
run $PY 111_fafr_table.py $INIT $SPEC
run $PY 92_plot_maps_simple.py $TAG $SPEC
run $PY 93_plot_attribution_overview.py $TAG $SPEC ts
for r in k p50; do
	for h in "" high; do run_or_stop $PY 89_plot_nino_comparison.py $SPEC rule=$r $h; done
done
for r in k p50; do for h in "" high; do run $PY 91_plot_hindcast_events.py bleaching $SPEC rule=$r $h; done; done
for h in "" high; do run $PY 97_plot_nino_forecast_main.py bleaching $SPEC rule=k $h paper; done
run $PY 108_plot_skill_overview.py     #Figure 1a includes the new initialisation
# Press figures (data for the press team in press/<init>/data/, figures in press/<init>/figures/)
run_or_stop $PY 100_press_data.py $TAG $SPEC
run $PY press/100_plot_press_figure.py $INIT
run $PY press/101_plot_heat_stress_figure.py $INIT
step "done ($FAILED local steps failed); other views of the forecast: submission_scripts/run_additional_diagnostics.sh $INIT"
grep -l "Traceback" $L/*.log || true
[ $FAILED -eq 0 ]
