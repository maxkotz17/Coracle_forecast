#!/bin/bash
# Past-only validation inputs from Andreas's expanding-window bias adjustments (user 2026-11-18), on the HPC from a clean shell:
#   57 fit=<end> for every fit and year 1985-2026 (cell counts, 2 CPUs ~1 min per year: one job per fit, years in sequence),
#   103 fit=<end> (forecast DHW at the validation surveys, 2 CPUs), then 104 (DHW past-only scores, 4 CPUs) after all 57 jobs.
# Usage: bash submission_scripts/run_expanding_window.sh [end year ...]   (default: every fit in coracle_utils.EXPANDING_DIR)
# Afterwards copy locally: skill/expanding/dhw_past_only*.csv -> data/skill/expanding/,
#   bleach_validation/expanding/*.parquet -> data/bleach_validation/expanding/; then 107 and 106 locally.
cd ~/Coracle_forecast
mkdir -p temp
FITS="$@"
if [ -z "$FITS" ]; then
  FITS=$(ls /esarchive/Coracle/forecast_sst/expanding_window/dhw/ | sed -n 's/^fit_2002-//p')
fi
ids=""
for f in $FITS; do
  j=$(sbatch --parsable -A bsc32 -q bsc_es -J c57_$f --cpus-per-task=2 --time=01:20:00 --output=temp/%x_%j.out --error=temp/%x_%j.err \
    --wrap="module load CONDA-FORGE/miniforge3-23.3.1-1; eval \"\$(conda shell.bash hook)\"; conda activate climate; for y in \$(seq 1985 2026); do python -u -W ignore 57_dhw_cell_counts.py \$y fit=$f || exit 1; done")
  ids="$ids:$j"
  sbatch -A bsc32 -q bsc_es -J s103_$f --cpus-per-task=2 --time=00:40:00 submission_scripts/run_py_part.sh 103_survey_dhw_expanding.py fit=$f
  echo "fit $f: 57 job $j"
done
for t in "" t8; do
  sbatch -A bsc32 -q bsc_es -J p104$t --dependency=afterok$ids --cpus-per-task=4 --time=01:00:00 submission_scripts/run_py_part.sh 104_dhw_past_only.py $t
done
