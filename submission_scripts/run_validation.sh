#!/bin/bash
# Hindcast validation (local), the full chain behind Figure 1 and the skill SI (user 2026-11-20: two independent tests, DHW >= 4 and
# bleaching >= 30%; restructured 2026-12-02, was run_skill_figures.sh). Run after the HPC inputs are copied to data/:
#   run_l5yo.sh (HPC; leave-5-years-out 23 / 24 / 57 / 76 / 103) and run_expanding_window.sh (HPC; 57 / 103 / 104 per expanding fit),
#   and after the impact models exist (109 v2_mixed full + LOYO fits, 105 pastmix_<Y>; run_impact_model.sh runs all of this).
# 1 static validation of the forecast product (survey DHW of the provided hindcasts): 47 / 41 / 75 v2_mixed [t30] -> the tuned k of the
#   forecast (41 bleaching_agreement_k_regional_allyears.csv, 10% and 30%; copied to the HPC for 19 / 90 / 99) and the reference rows of 106
# 2 leave-out test: 47 / 41 / 75 v2_mixed [t30] l5yo, 59 l5yo -> 78 (DHW, bleaching), 94 (skill breakdown), 96 (by init month),
#   80 + 87 t30 l5yo (fixed-effect variants)
# 3 rolling past-only test: 106 (bleaching), 104's DHW scores from the HPC -> 78 pastonly
# 4 Figure 1: 108
# Afterwards (if the k changed): rerun 19 / 20 for every init, 90 for 2015 / 2023 and 99 on the HPC (run_impact_model.sh does this).
# Usage (local): nohup bash submission_scripts/run_validation.sh > logs_l5yo/validation.log 2>&1 &
L=logs_l5yo
. "$(dirname "$0")/driver_utils.sh"
# 1 static (forecast k)
for t in "" t30; do
	run_or_stop $PY 47_probabilistic_skill.py $SPEC $t
	run_or_stop $PY 41_tune_bleaching_agreement.py $SPEC $t
	run_or_stop $PY 75_skill_vs_climatology.py $SPEC $t
done
push_hpc model_outputs/$SPEC/bleaching_agreement_k_regional_allyears.csv $HPC_REPO/model_outputs/$SPEC
push_hpc model_outputs/$SPEC/t30/bleaching_agreement_k_regional_allyears.csv $HPC_REPO/model_outputs/$SPEC/t30
# 2 leave-out test
for t in "" t30; do
	run_or_stop $PY 47_probabilistic_skill.py $SPEC $t l5yo
	run_or_stop $PY 41_tune_bleaching_agreement.py $SPEC $t l5yo
	run_or_stop $PY 75_skill_vs_climatology.py $SPEC $t l5yo
done
run_or_stop $PY 59_anomcorr_shuffle.py l5yo
run $PY 78_plot_skill_scores_SI.py $SPEC l5yo
run $PY 78_plot_skill_scores_SI.py $SPEC t30 l5yo
run $PY 94_plot_skill_breakdown_SI.py $SPEC
run $PY 96_plot_skill_by_initmonth.py
run_or_stop $PY 80_baseline_adjusted_skill.py $SPEC
run $PY 87_fe_skill_variants.py $SPEC t30 l5yo
# 3 rolling past-only test
run_or_stop $PY 106_bleaching_past_only.py
run $PY 78_plot_skill_scores_SI.py $SPEC pastonly
# 4 Figure 1
run $PY 108_plot_skill_overview_pastonly.py $SPEC
step "done ($FAILED steps failed)"
[ $FAILED -eq 0 ]
