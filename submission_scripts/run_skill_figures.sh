#!/bin/bash
# Hindcast skill tests: the full set of skill figures (user 2026-11-20, two independent tests, DHW >= 4 and bleaching >= 30%), run locally
# after the HPC inputs are copied (submission_scripts/run_l5yo.sh: L5YO 23/24/57/76/103; run_expanding_window.sh: 57/103/104 for the
# expanding-window fits) and the impact models exist (53 v2_mixed LOYO fits, 105 pastmix_<Y>):
#  leave-out test (leave-5-years-out DHW + leave-one-year-out impact models, k, climatology):
#    47 / 41 / 75 v2_mixed [t30] l5yo, 59 l5yo -> 78 v2_mixed l5yo (DHW) and t30 l5yo (bleaching), 94 (skill breakdown), 96 (by init month),
#    87 t30 l5yo (fixed-effect variants; needs 80's baseline_adjusted_targets.csv)
#  rolling past-only test: 106 (bleaching; reference rows from the static v2_mixed 47 / 75 outputs of run_v2_validation_forecast.sh),
#    104 from the HPC (DHW) -> 78 pastonly
#  Figure 1: 108
# Usage: nohup bash submission_scripts/run_skill_figures.sh > logs_l5yo/skill_figures.log 2>&1 &
cd ~/Documents/projects/Coracle_forecast
SPEC=v2_mixed
PY=/home/mkotz/anaconda3/envs/FAIR/bin/python
L=logs_l5yo
mkdir -p $L
step(){ echo "$(date '+%a %H:%M') $*"; }
run(){ step "$*"; "$@" > "$L/$(echo "${*:2}" | tr ' /=' '___').log" 2>&1 || { step "FAILED: $*"; exit 1; }; }
for t in "" t30; do
	run $PY 47_probabilistic_skill.py $SPEC $t l5yo
	run $PY 41_tune_bleaching_agreement.py $SPEC $t l5yo
	run $PY 75_skill_vs_climatology.py $SPEC $t l5yo
done
run $PY 59_anomcorr_shuffle.py l5yo
run $PY 78_plot_skill_scores_SI.py $SPEC l5yo
run $PY 78_plot_skill_scores_SI.py $SPEC t30 l5yo
run $PY 94_plot_skill_breakdown_SI.py $SPEC
run $PY 96_plot_skill_by_initmonth.py
run $PY 87_fe_skill_variants.py $SPEC t30 l5yo
run $PY 106_bleaching_past_only.py
run $PY 78_plot_skill_scores_SI.py $SPEC pastonly
run $PY 108_plot_skill_overview_pastonly.py $SPEC
step "done"
