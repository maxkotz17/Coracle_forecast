#!/bin/bash
# Forecast verification chain: (1) observed hotspots for March 2025 (missing from the archive) at all
# cells, (2) observed DHW / persistence / climatology per part (22), (3) hindcast counts per year (23).
# Run from ~/Coracle_forecast in a clean shell (conda not activated).
set -e
ENV='module load CONDA-FORGE/miniforge3-23.3.1-1; eval "$(conda shell.bash hook)"; conda activate climate'
j0=$(sbatch --parsable -A bsc32 -q bsc_es -J obs_mar -o temp/%x_%j.out -e temp/%x_%j.err -c 2 -t 00:30:00 \
	--wrap "$ENV; python -u -W ignore -c 'import importlib,pandas as pd; p=importlib.import_module(\"04_preinit_obs\"); p.extract_days(pd.date_range(\"2025-03-01\",\"2025-03-31\"),\"pixels\")'")
dep=""
for p in $(seq 1 8); do
	j=$(sbatch --parsable -A bsc32 -q bsc_es -J obs_dhw --dependency=afterok:$j0 submission_scripts/run_py_part.sh 22_obs_dhw_pixels.py $p)
	dep=$dep:$j
done
for y in $(seq 1985 2026); do
	sbatch --parsable -A bsc32 -q bsc_es -J hc_counts --dependency=afterok$dep submission_scripts/run_py_part.sh 23_hindcast_counts.py $y > /dev/null
done
echo "Submitted: March extraction $j0, 22 jobs$dep, 42 hindcast-count jobs"
