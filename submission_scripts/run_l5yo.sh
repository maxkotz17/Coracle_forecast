#!/bin/bash
# Inputs of the leave-out hindcast test (leave-5-years-out bias adjustment, coracle_utils.L5YO_DIR), on the HPC from a clean shell in ~/Coracle_forecast:
#   57 fit=l5yo for every year (one job) -> 76_dhw_skill.py leaveout (DHW >= 4 scores, by initialisation month, temporal skill); 103 fit=l5yo (DHW at the validation surveys)
# Afterwards copy locally: OUT_DIR/skill/dhw4/*.csv -> data/skill/dhw4/, OUT_DIR/bleach_validation/l5yo/survey_forecast_dhw_v2.parquet -> data/bleach_validation/l5yo/; then
# submission_scripts/run_validation.sh. (Until 2026-12-06 also 23 / 24 and the former 76; legacy/.)
cd ~/Coracle_forecast
mkdir -p temp
ENV='module load CONDA-FORGE/miniforge3-23.3.1-1; eval "$(conda shell.bash hook)"; conda activate climate'
j57=$(sbatch --parsable -A bsc32 -q bsc_es -J l57 --cpus-per-task=2 --time=01:30:00 --output=temp/%x_%j.out --error=temp/%x_%j.err \
  --wrap="$ENV; for y in \$(seq 1985 2025); do python -u -W ignore 57_dhw_cell_counts.py \$y fit=l5yo || exit 1; done")
j76=$(sbatch --parsable -A bsc32 -q bsc_es -J l76 --dependency=afterok:$j57 --cpus-per-task=8 --time=01:30:00 submission_scripts/run_py_part.sh 76_dhw_skill.py leaveout)
j103=$(sbatch --parsable -A bsc32 -q bsc_es -J l103 --cpus-per-task=2 --time=00:40:00 submission_scripts/run_py_part.sh 103_survey_dhw_expanding.py fit=l5yo)
echo "57: $j57 | 76: $j76 | 103: $j103"
