#!/bin/bash
# Additional views of the same forecasts, not (yet) used in the paper or the press figures (user 2026-12-02: kept, may enter the SI).
# Run after run_new_init.sh for the same initialisation (needs its outputs in data/, and 89's observed series for each rule).
# 1 HPC: 61 ensemble-median monthly DHW per location and lead (for 62)
# 2 local:
#   09 regional time series of DHW >= 4 / 8 and bleaching >= 10 / 30% per product (k, p50)    -> figs/Nino_forecast/<spec>/timeseries_pixels_*
#   12 combined forecast | attribution maps (4 x 2)                                            -> maps_combined_pixels_*
#   62 monthly maps of the init and the GIF over inits                                        -> monthly maps + GIF
#   21 / 35 exceedance and FAFR curves, global / per province                                  -> exceedance_FAFR_*
#   52 GIF of 09 over inits; 85 forecast evolution over inits; 89 figures (all rules, by run_new_init.sh)
#   91 hindcast-event figures of the other rules / variables; 95 attribution time series
#   93 ts (trial with the top row of time series); 97 the other variants of the main forecast figure (uncertainty bands, DHW)
# Usage (local): nohup bash submission_scripts/run_additional_diagnostics.sh <init YYYY-MM> [--local] > logs_v2/init_<init>/diagnostics.log 2>&1 &
#   --local: skip the HPC step (62 then uses the monthly-map data already in data/monthly_maps/)
INIT=$1
[ -z "$INIT" ] && { echo "Usage: run_additional_diagnostics.sh <init YYYY-MM> [--local]"; exit 1; }
L=logs_v2/init_$INIT/diagnostics
. "$(dirname "$0")/driver_utils.sh"
TAG=${INIT}_dGMT2025_coraltemp

if [ "$2" != "--local" ]; then
	J=$(py mm 00:40:00 2 - 61_monthly_map_data.py $TAG)
	wait_ok "$J"
	fetch $FA/monthly_maps/monthly_dhw_$TAG.csv.gz data/monthly_maps
fi

for r in k p50; do run $PY 09_plot_timeseries.py $TAG pixels $SPEC rule=$r; done
run $PY 12_plot_maps.py $TAG pixels $SPEC
run $PY 62_plot_monthly_maps.py $TAG $SPEC
run $PY 62_plot_monthly_maps.py gif $SPEC
run $PY 21_plot_exceedance_FAFR.py ${TAG}_leads2-7 $SPEC
run $PY 35_plot_exceedance_FAFR_regions.py ${TAG}_leads2-7 $SPEC
run $PY 52_timeseries_gif.py $SPEC
run $PY 93_plot_attribution_overview.py $TAG $SPEC ts
for r in k p50 kn; do
	for h in "" high; do
		run $PY 85_plot_forecast_evolution.py $SPEC rule=$r $h
		for mode in dhw bleaching; do run $PY 91_plot_hindcast_events.py $mode $SPEC rule=$r $h; done
	done
done
run $PY 95_plot_attribution_timeseries.py bleaching $SPEC rule=kn high
for a in "bleaching rule=kn" "bleaching rule=kn high" "dhw rule=k" "dhw rule=k high"; do
	for u in "" uncertainty uncertainty=raw uncertainty=rules; do run $PY 97_plot_nino_forecast_main.py $a $SPEC $u; done
done
step "done ($FAILED steps failed)"
grep -l "Traceback" $L/*.log || true
[ $FAILED -eq 0 ]
