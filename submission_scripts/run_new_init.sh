#!/bin/bash
# Add a new forecast initialization to the 2026/27 El Nino forecast (first used for 2026-11, user 2026-11-10).
# Before: download the daily CoralTemp hotspots up to the latest day on the internet login node (bsc400019@n4login0.bsc.es,
# into CORALTEMP_DAILY_DIR), set coracle_utils.LATEST_INIT, commit and push to hpc.
# HPC (chained with SLURM dependencies): 04 extract the new observed days (pixels + sites) -> 05 pixels (8 parts) + sites
# (05/06/08/09) and 22 observed monthly DHW (8 parts) -> 19 / 20 / 61 for the new init, 88 observed El Nino windows;
# 57 for the init's year + 22 -> 98 (Figure 1a series, 94).
# Local: copy the outputs back, per-init figures of the new init, cross-init figures (GIFs, 85, 89, 91, 95), tables.
# Hindcast validation is not rerun: it uses target months up to HINDCAST_END only.
# Usage (local): nohup bash submission_scripts/run_new_init.sh 2026-11 > logs_v2/init_2026-11/driver.log 2>&1 &
cd ~/Documents/projects/Coracle_forecast
INIT=$1
SPEC=v2_mixed
PY=/home/mkotz/anaconda3/envs/FAIR/bin/python
L=logs_v2/init_$INIT
mkdir -p $L
FA=/esarchive/Coracle/forecast_attr
TAG=${INIT}_dGMT2025_coraltemp
FAILED=0
step(){ echo "$(date '+%a %H:%M') $*"; }
run(){ step "$*"; "$@" > "$L/$(echo "${*:2}" | tr ' /=' '___').log" 2>&1 || { step "FAILED: $*"; FAILED=$((FAILED+1)); }; }
#sbatch on the HPC from a clean shell, prints the job id: sub <name> <time> <cpus> <dependency or -> <script> <args...>
sub(){
	local dep=""; [ "$4" != "-" ] && dep="--dependency=afterok:$4"
	ssh -o BatchMode=yes nord4 "env -i HOME=\$HOME bash -lc 'cd ~/Coracle_forecast && sbatch --parsable -A bsc32 -q bsc_es -J $1 -t $2 -c $3 $dep ${*:5}'" | tail -1
}
py(){ local n=$1 t=$2 c=$3 d=$4; shift 4; sub $n $t $c $d submission_scripts/run_py_part.sh "$@"; }
wait_ok(){
	local ids="$1" pat out
	pat=$(echo $ids | tr ' ' '|')
	step "waiting for HPC jobs $ids"
	while true; do
		if out=$(ssh -o BatchMode=yes nord4 'squeue -u $USER -h -o %i'); then
			echo "$out" | grep -qE "^($pat)$" || break
		fi
		sleep 60
	done
	sleep 30
	local st=$(ssh -o BatchMode=yes nord4 "sacct -n -X -P -j $(echo $ids | tr ' ' ',') -o JobID,JobName,State,Elapsed")
	echo "$st"
	if echo "$st" | grep -v COMPLETED | grep -q .; then step "HPC job(s) not completed: stopping"; exit 1; fi
}

# 1. HPC jobs
X=$(py ext 00:40:00 2 - 04_preinit_obs.py all 2025-11-01 pixels)
XS=$(py exts 00:20:00 1 $X 04_preinit_obs.py all 2025-11-01 sites)
A="$X $XS"; P=""; O=""
for k in 1 2 3 4 5 6 7 8; do
	j=$(sub fc$k 00:20:00 8 $X submission_scripts/run_forecast_pixels.sh $INIT $k); P="$P:$j"; A="$A $j"
	j=$(py obs$k 00:20:00 8 $X 22_obs_dhw_pixels.py $k); O="$O:$j"; A="$A $j"
done
A="$A $(sub fcs 01:00:00 8 $XS submission_scripts/run_forecast_sites.sh $INIT)"
A="$A $(py agg 00:40:00 8 ${P:1} 19_pixels_aggregate.py $TAG $SPEC) $(py exc 00:40:00 8 ${P:1} 20_exceedance_curves.py $TAG 2 7 $SPEC)"
A="$A $(py mm 00:40:00 2 ${P:1} 61_monthly_map_data.py $TAG) $(py nino 00:20:00 2 ${O:1} 88_obs_nino_dhw.py)"
CC=$(py cc 00:20:00 2 - 57_dhw_cell_counts.py ${INIT:0:4})     #Figure 1a beyond the hindcast period (98)
A="$A $CC $(py gpct 00:20:00 2 $CC$O 98_global_pct_recent.py)"
step "submitted HPC jobs: $A"
wait_ok "$A"

# 2. Outputs back
scp -q "nord4:$FA/{pixel_metrics_${TAG}_$SPEC.csv,region_timeseries_pixels_${TAG}_$SPEC.csv,forecast_stats_pixels_${TAG}_leads2-7_$SPEC.csv,FAFR_curves_pixels_${TAG}_leads2-7_$SPEC.csv,exceedance_curves_pixels_${TAG}_leads2-7_$SPEC.csv,obs_dhw_nino_windows.parquet}" data/ || exit 1
scp -q "nord4:$FA/monthly_maps/monthly_dhw_$TAG.csv.gz" data/monthly_maps/ || exit 1
scp -q "nord4:$FA/skill/global_pct_recent.csv" data/skill/ || exit 1

# 3. Figures and tables
run $PY 09_plot_timeseries.py $TAG pixels $SPEC
run $PY 12_plot_maps.py $TAG pixels $SPEC
run $PY 62_plot_monthly_maps.py $TAG $SPEC
run $PY 21_plot_exceedance_FAFR.py ${TAG}_leads2-7 $SPEC
run $PY 35_plot_exceedance_FAFR_regions.py ${TAG}_leads2-7 $SPEC
run $PY 52_timeseries_gif.py $SPEC
run $PY 62_plot_monthly_maps.py gif $SPEC
run $PY 83_forecast_exposure_table.py $INIT $SPEC
run $PY 92_plot_maps_simple.py $TAG $SPEC
run $PY 93_plot_attribution_overview.py $TAG $SPEC
for r in k p50 kn; do
	for h in "" high; do
		run $PY 85_plot_forecast_evolution.py $SPEC rule=$r $h
		run $PY 89_plot_nino_comparison.py $SPEC rule=$r $h
		for mode in dhw bleaching; do run $PY 91_plot_hindcast_events.py $mode $SPEC rule=$r $h; done
	done
done
run $PY 95_plot_attribution_timeseries.py bleaching $SPEC rule=kn high
for a in "bleaching rule=kn" "bleaching rule=kn high" "dhw rule=k" "dhw rule=k high"; do
	for u in "" uncertainty uncertainty=raw uncertainty=rules; do run $PY 97_plot_nino_forecast_main.py $a $SPEC $u; done
done
run $PY 94_plot_skill_figures.py $SPEC
step "done ($FAILED local steps failed)"
grep -l "Traceback" $L/*.log
