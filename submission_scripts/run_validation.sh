#!/bin/bash
# Hindcast validation (local), the full chain behind Figure 1 and the skill SI (2026-12-06 version: two independent tests, DHW >= 4, bleaching >= 10% (five provinces) and
# >= 30% (without the NW Pacific), scored by skilltests.py). Run after the HPC inputs are copied to data/: run_l5yo.sh and run_expanding_window.sh (HPC), and after the impact
# models exist (109, 105; run_impact_model.sh runs all of this).
# 1 forecast k: 47 / 41 v2_mixed [t30] on the provided hindcasts (41 bleaching_agreement_k_regional[_allyears].csv; copied to the HPC for 19 / 90 / 99)
# 2 leave-out test: 47 / 41 v2_mixed [t30] l5yo -> 75 [t30]; 80 -> 87 (fixed-effect variants, 30%)
# 3 past-only test and the leave-out test on the same years: 106 (both thresholds)
# 4 figures and tables: 78 (all SI skill scores), 94 (temporal skill), 108 (Figure 1, past-only and leave-out versions)
# Afterwards (if the k changed): rerun 19 / 20 for every init, 90 for 2015 / 2023 and 99 on the HPC (run_impact_model.sh does this).
# Usage (local): nohup bash submission_scripts/run_validation.sh > logs_l5yo/validation.log 2>&1 &
L=logs_l5yo
. "$(dirname "$0")/driver_utils.sh"
for t in "" t30; do
	run_or_stop $PY 47_probabilistic_skill.py $SPEC $t
	run_or_stop $PY 41_tune_bleaching_agreement.py $SPEC $t
	for f in bleaching_agreement_k_regional_allyears.csv bleaching_agreement_k_regional.csv; do push_hpc model_outputs/$SPEC/$t/$f $HPC_REPO/model_outputs/$SPEC/$t; done
	run_or_stop $PY 47_probabilistic_skill.py $SPEC $t l5yo
	run_or_stop $PY 41_tune_bleaching_agreement.py $SPEC $t l5yo
	run_or_stop $PY 75_bleaching_skill_leaveout.py $SPEC $t
done
run_or_stop $PY 80_baseline_adjusted_skill.py $SPEC
run_or_stop $PY 87_fe_skill_variants.py $SPEC t30 l5yo
run_or_stop $PY 106_bleaching_skill_pastonly.py
run $PY 78_plot_skill_scores.py
run $PY 94_plot_temporal_skill.py
run $PY 108_plot_skill_overview.py
step "done ($FAILED steps failed)"
[ $FAILED -eq 0 ]
