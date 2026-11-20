#!/bin/bash
# HISTORICAL (rerun of 2026-11-06): 60 / 77 / 84 were removed and 94 renamed 94_plot_skill_breakdown_SI.py in the clean-up of 2026-11-20;
# for the skill figures use submission_scripts/run_skill_figures.sh.
# Full rerun after a change of the coral reef provinces (63, 70; user 2026-11-06: Coral Triangle rejoined, Central Pacific renamed):
# impact models (53, 67/68), hindcast validation (HPC 24, 76, 79; local 31, 41, 47, 75 and figures / tables) and forecast (HPC
# 19, 20, 90, 50; local maps, curves, time series, tables). Not rerun because they do not read the provinces: 05, 22, 23, 26, 57,
# 61, 71, 88. Stops if an HPC job fails, so no figure is built from stale outputs.
# Usage (local, after committing and pushing to hpc): nohup bash submission_scripts/run_provinces_rerun.sh > logs_v2/provinces/driver.log 2>&1 &
cd ~/Documents/projects/Coracle_forecast
SPEC=v2_mixed
PY=/home/mkotz/anaconda3/envs/FAIR/bin/python
L=logs_v2/provinces
mkdir -p $L
INITS="05 06 07 08 09 10"
FA=/esarchive/Coracle/forecast_attr
OUT=model_outputs/$SPEC
FAILED=0
step(){ echo "$(date '+%a %H:%M') $*"; }
run(){ step "$*"; "$@" > "$L/$(echo "${*:2}" | tr ' /=' '___').log" 2>&1 || { step "FAILED: $*"; FAILED=$((FAILED+1)); }; }
#sbatch on the HPC from a clean shell, prints the job id: sub <name> <time> <cpus> <script.py> <args...>
sub(){ ssh -o BatchMode=yes nord4 "env -i HOME=\$HOME bash -lc 'cd ~/Coracle_forecast && sbatch --parsable -A bsc32 -q bsc_es -J $1 -t $2 -c $3 submission_scripts/run_py_part.sh ${*:4}'" | tail -1; }
#Wait for job ids (ssh errors keep waiting), then stop unless all completed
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

# 1. Impact models and province tables (53 was started separately)
while pgrep -f 53_impact_models_v2.R > /dev/null; do sleep 30; done
grep -q "Saved v2_linear" $L/53.log || { step "53 did not finish: stopping"; exit 1; }
run Rscript 67_binned_linear_sigmoid.R
run $PY 68_plot_binned_linear_sigmoid.py
run $PY 86_province_mapping_table.py
run $PY 74_benchmark_sources_table.py
run $PY 55_bias_decomposition.py

# 2. Province tables and impact models to the HPC; DHW validation and k, East Africa diagnostics
step "syncing provinces to the HPC"
scp -q data/impact_regions.csv nord4:Coracle_forecast/data/ || exit 1
scp -q $OUT/params.csv $OUT/vcov_*.csv $OUT/fixed_effects.csv.gz nord4:Coracle_forecast/$OUT/ || exit 1
ssh -o BatchMode=yes nord4 'rm -f ~/Coracle_forecast/'$OUT'/vcov_Coral_Triangle_S.csv ~/Coracle_forecast/'$OUT'/vcov_Coral_Triangle_NE.csv ~/Coracle_forecast/'$OUT'/vcov_SW_Pacific.csv'
ssh -o BatchMode=yes nord4 'bash -lc "module load CONDA-FORGE/miniforge3-23.3.1-1; eval \"\$(conda shell.bash hook)\"; conda activate climate; cd ~/Coracle_forecast; python 70_forecast_regions.py"' || exit 1
A="$(sub sk24 01:00:00 8 24_skill_metrics.py) $(sub dhwk 01:00:00 8 79_tune_dhw_k.py) $(sub dhwclim 01:30:00 4 76_dhw_vs_climatology.py) $(sub dhwcl8 00:45:00 4 76_dhw_vs_climatology.py t8) $(sub dhwunit 00:30:00 4 76_dhw_vs_climatology.py unitsonly) $(sub eadiag 01:00:00 4 50_east_africa_diagnostics.py)"
step "submitted validation jobs: $A"

# 3. Bleaching k (41): read by 19 and 90
run $PY 31_bleaching_roc_pooled.py loyo $SPEC
run $PY 41_tune_bleaching_agreement.py $SPEC
run $PY 41_tune_bleaching_agreement.py $SPEC t30
wait_ok "$A"
scp -q "nord4:$FA/skill/{global_pct_by_init.csv,regional_pct_timeseries.csv,skill_cells.csv,skill_regional_pct.csv,dhw_vs_clim.csv,dhw_vs_clim_t8.csv,dhw_within_site_sedi.csv,dhw_within_site_sedi_t8.csv,dhw_unit_counts.npz}" data/skill/ || exit 1
scp -q "nord4:$FA/ea_diagnostics/{monthly.csv,pixels.csv,sd.csv}" data/ea_diagnostics/ || exit 1
scp -q "nord4:Coracle_forecast/model_outputs/{dhw_k_regional.csv,dhw_k_regional_allyears.csv}" model_outputs/ || exit 1
scp -q $OUT/bleaching_agreement_k_regional_allyears.csv $OUT/bleaching_agreement_k_regional.csv nord4:Coracle_forecast/$OUT/ || exit 1
scp -q $OUT/t30/bleaching_agreement_k_regional_allyears.csv $OUT/t30/bleaching_agreement_k_regional.csv nord4:Coracle_forecast/$OUT/t30/ || exit 1

# 4. Forecast and hindcast-event jobs
B=""
for m in $INITS; do
	tag=2026-${m}_dGMT2025_coraltemp
	B="$B $(sub agg$m 00:40:00 8 19_pixels_aggregate.py $tag $SPEC) $(sub exc$m 00:40:00 8 20_exceedance_curves.py $tag 2 7 $SPEC)"
done
for y in 2015 2023; do B="$B $(sub ev$y 00:40:00 8 90_hindcast_event_series.py $y $SPEC)"; done
step "submitted forecast jobs:$B"

# 5. Bleaching validation, figures and tables
for t in "" t30; do
	run $PY 47_probabilistic_skill.py $SPEC $t
	run $PY 75_skill_vs_climatology.py $SPEC $t
	run $PY 78_plot_skill_scores_SI.py $SPEC $t
done
run $PY 59_anomcorr_shuffle.py
run $PY 80_baseline_adjusted_skill.py $SPEC
run $PY 87_fe_skill_variants.py $SPEC
run $PY 81_climatology_dhw_correlation.py $SPEC
run $PY 82_swap_independence.py $SPEC
run $PY 60_plot_skill_overview_v2.py $SPEC
run $PY 60_plot_skill_overview_v2.py $SPEC anomcorr
run $PY 60_plot_skill_overview_v2.py $SPEC four
run $PY 77_plot_skill_vs_climatology.py $SPEC
run $PY 84_skill_overview_table.py $SPEC
run $PY 94_plot_skill_figures.py $SPEC

# 6. Forecast products
wait_ok "$(echo $B)"
for m in $INITS; do
	tag=2026-${m}_dGMT2025_coraltemp
	scp -q "nord4:$FA/{pixel_metrics_${tag}_$SPEC.csv,region_timeseries_pixels_${tag}_$SPEC.csv,forecast_stats_pixels_${tag}_leads2-7_$SPEC.csv,FAFR_curves_pixels_${tag}_leads2-7_$SPEC.csv,exceedance_curves_pixels_${tag}_leads2-7_$SPEC.csv}" data/ || exit 1
	run $PY 09_plot_timeseries.py $tag pixels $SPEC
	run $PY 12_plot_maps.py $tag pixels $SPEC
	run $PY 62_plot_monthly_maps.py $tag $SPEC
	run $PY 21_plot_exceedance_FAFR.py ${tag}_leads2-7 $SPEC
	run $PY 35_plot_exceedance_FAFR_regions.py ${tag}_leads2-7 $SPEC
done
scp -q "nord4:$FA/{hindcast_event_2015_$SPEC.csv,hindcast_event_2023_$SPEC.csv}" data/ || exit 1
run $PY 52_timeseries_gif.py $SPEC
run $PY 62_plot_monthly_maps.py gif $SPEC
run $PY 51_plot_east_africa_diagnostics.py
run $PY 83_forecast_exposure_table.py 2026-10 $SPEC
run $PY 92_plot_maps_simple.py 2026-10_dGMT2025_coraltemp $SPEC
run $PY 93_plot_attribution_overview.py 2026-10_dGMT2025_coraltemp $SPEC
for r in k p50 kn; do
	for h in "" high; do
		run $PY 85_plot_forecast_evolution.py $SPEC rule=$r $h
		run $PY 89_plot_nino_comparison.py $SPEC rule=$r $h
		for mode in dhw bleaching; do run $PY 91_plot_hindcast_events.py $mode $SPEC rule=$r $h; done
		for y in 2015 2023; do [ $r = kn ] || run $PY 91_plot_hindcast_events.py $y $SPEC rule=$r $h; done
	done
done
run $PY 95_plot_attribution_timeseries.py bleaching $SPEC rule=kn high
step "done ($FAILED local steps failed)"
grep -l "Traceback" $L/*.log
