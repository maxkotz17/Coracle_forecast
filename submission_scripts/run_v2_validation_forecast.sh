#!/bin/bash
# Full rerun of the v2_mixed hindcast validation and forecast products after a change of the benchmark sample / impact
# models (53), run locally (user 2026-10-30: rerun after the review of the external additions). HPC jobs 26 v2, 71 and 20
# (per init) must have been submitted; 19 is submitted here after 41. Waits for the HPC jobs by name, copies outputs, runs:
#  validation (LOYO impact models of 53, k tuned per impact region and lead in 41): 31 loyo -> 41 -> 47 -> 56 -> 72 staged
#    (random-year observed DHW with the true model = exposure; with a random regional model, survey-weighted and uniform =
#    full system) -> 73, for bleaching >= 10% and >= 40%; 75 (skill vs the LOYO climatology);
#    figures 60, 77, and 54 with sig=obs and sig=full_uniform
#  forecast: 09, 12, 21, 35, 62 per init, GIFs 52 and 62
# Usage: nohup bash submission_scripts/run_v2_validation_forecast.sh > logs_v2/driver.log 2>&1 &
cd ~/Documents/projects/Coracle_forecast
SPEC=v2_mixed
PY=/home/mkotz/anaconda3/envs/FAIR/bin/python
L=logs_v2
mkdir -p $L
INITS="05 06 07 08 09 10"
FA=/esarchive/Coracle/forecast_attr
step(){ echo "$(date '+%a %H:%M') $*"; }
run(){ step "$*"; "$@" > "$L/$(echo "${*:2}" | tr ' /=' '___').log" 2>&1 || step "FAILED: $*"; }
wait_jobs(){ while ssh -o BatchMode=yes nord4 "squeue -u \$USER -h -o %j | grep -qE '$1'" 2>/dev/null; do sleep 60; done; }

# 1. Validation inputs from the HPC (26 v2, 71)
step "waiting for HPC jobs surv_v2 / dhwall"
wait_jobs "^(surv_v2|dhwall)$"
for f in surveys_v2.csv survey_forecast_dhw_v2.parquet survey_clim_dhw_v2.csv survey_dhw_allyears.npz; do
	scp -q nord4:$FA/bleach_validation/$f data/bleach_validation/ || step "FAILED copy $f"
done

# 2. Validation chain; k per impact region and lead (41) first: its all-years k is the bleaching rule of the forecasts (19)
run $PY 31_bleaching_roc_pooled.py loyo $SPEC
run $PY 41_tune_bleaching_agreement.py $SPEC
run $PY 41_tune_bleaching_agreement.py $SPEC t40
ssh nord4 "mkdir -p ~/Coracle_forecast/model_outputs/$SPEC/t40"
scp -q model_outputs/$SPEC/bleaching_agreement_k_regional_allyears.csv nord4:Coracle_forecast/model_outputs/$SPEC/ &&
	scp -q model_outputs/$SPEC/t40/bleaching_agreement_k_regional_allyears.csv nord4:Coracle_forecast/model_outputs/$SPEC/t40/ || step "FAILED copy k"
for m in $INITS; do
	ssh nord4 "env -i HOME=\$HOME bash -lc 'cd ~/Coracle_forecast && sbatch -A bsc32 -q bsc_es -J agg$m -t 00:40:00 submission_scripts/run_py_part.sh 19_pixels_aggregate.py 2026-${m}_dGMT2025_coraltemp $SPEC'" 2>&1 | tail -1
done
for t in "" t40; do
	run $PY 47_probabilistic_skill.py $SPEC $t
	run $PY 56_shuffle_significance.py $SPEC $t
	run $PY 72_random_year_significance.py $SPEC $t staged
	run $PY 73_climatology_permutation.py $SPEC $t
	run $PY 75_skill_vs_climatology.py $SPEC $t
done
#Figure 1 and 77: tests against the LOYO climatology (75 here, 76 on the HPC -> data/skill/dhw_vs_clim.csv)
run $PY 60_plot_skill_overview_v2.py $SPEC
run $PY 77_plot_skill_vs_climatology.py $SPEC
for sg in obs full_uniform; do
	for t in "" t40; do
		run $PY 54_plot_bleaching_products.py $SPEC $t sig=$sg
		run $PY 54_plot_bleaching_products.py $SPEC regions $t sig=$sg
		run $PY 54_plot_bleaching_products.py $SPEC regions elnino $t sig=$sg
	done
done

# 3. Forecast products from the HPC (19, 20)
step "waiting for HPC jobs agg / exc"
wait_jobs "^(agg|exc)"
for m in $INITS; do
	tag=2026-${m}_dGMT2025_coraltemp
	scp -q "nord4:$FA/{pixel_metrics_${tag}_$SPEC.csv,region_timeseries_pixels_${tag}_$SPEC.csv,forecast_stats_pixels_${tag}_leads2-7_$SPEC.csv,FAFR_curves_pixels_${tag}_leads2-7_$SPEC.csv,exceedance_curves_pixels_${tag}_leads2-7_$SPEC.csv}" data/ || step "FAILED copy $tag"
	run $PY 09_plot_timeseries.py $tag pixels $SPEC
	run $PY 12_plot_maps.py $tag pixels $SPEC
	run $PY 62_plot_monthly_maps.py $tag $SPEC
	run $PY 21_plot_exceedance_FAFR.py ${tag}_leads2-7 $SPEC
	run $PY 35_plot_exceedance_FAFR_regions.py ${tag}_leads2-7 $SPEC
done
run $PY 52_timeseries_gif.py $SPEC
run $PY 62_plot_monthly_maps.py gif $SPEC
step "done"
grep -l "Traceback" $L/*.log
