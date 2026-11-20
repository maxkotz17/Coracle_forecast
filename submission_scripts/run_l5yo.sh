#!/bin/bash
# Leave-5-years-out hindcast validation inputs (user 2026-11-20; Andreas's leave_5_years_out/dhw/, coracle_utils.L5YO_DIR), on the HPC
# from a clean shell in ~/Coracle_forecast (then locally submission_scripts/run_skill_figures.sh):
#   23 fit=l5yo per year 1985-2025 -> 24 fit=l5yo (regional % series for the anomaly correlation, 59)
#   57 fit=l5yo for every year (one job) -> 76 fit=l5yo (cell-level scores, k and climatology leave-one-year-out, within-cell SEDI;
#   ~40 min) and 76 fit=l5yo initmonth (scores per target calendar month, for 96)
#   103 fit=l5yo (forecast DHW at the v2 validation surveys, read by 47 / 41 with the argument l5yo)
# Afterwards copy locally: OUT_DIR/skill/l5yo/{dhw_vs_clim.csv,dhw_vs_clim_tm.csv,dhw_within_site_sedi.csv,regional_pct_timeseries.csv,
#   skill_regional_pct.csv} -> data/skill/l5yo/,
#   OUT_DIR/bleach_validation/l5yo/survey_forecast_dhw_v2.parquet -> data/bleach_validation/l5yo/
cd ~/Coracle_forecast
mkdir -p temp
ENV='module load CONDA-FORGE/miniforge3-23.3.1-1; eval "$(conda shell.bash hook)"; conda activate climate'
dep23=""
for y in $(seq 1985 2025); do
  j=$(sbatch --parsable -A bsc32 -q bsc_es -J l23_$y --cpus-per-task=8 --time=00:45:00 submission_scripts/run_py_part.sh 23_hindcast_counts.py $y fit=l5yo)
  dep23="$dep23:$j"
done
j24=$(sbatch --parsable -A bsc32 -q bsc_es -J l24 --dependency=afterok$dep23 --cpus-per-task=8 --time=01:00:00 submission_scripts/run_py_part.sh 24_skill_metrics.py fit=l5yo)
j57=$(sbatch --parsable -A bsc32 -q bsc_es -J l57 --cpus-per-task=2 --time=01:30:00 --output=temp/%x_%j.out --error=temp/%x_%j.err \
  --wrap="$ENV; for y in \$(seq 1985 2025); do python -u -W ignore 57_dhw_cell_counts.py \$y fit=l5yo || exit 1; done")
for a in "" initmonth; do
  sbatch -A bsc32 -q bsc_es -J l76$a --dependency=afterok:$j57 --cpus-per-task=4 --time=01:00:00 submission_scripts/run_py_part.sh 76_dhw_vs_climatology.py fit=l5yo $a
done
j103=$(sbatch --parsable -A bsc32 -q bsc_es -J l103 --cpus-per-task=2 --time=00:40:00 submission_scripts/run_py_part.sh 103_survey_dhw_expanding.py fit=l5yo)
echo "23: $dep23 | 24: $j24 | 57: $j57 | 103: $j103"
