#!/bin/bash
# Forecast attribution at the Coracle sites for one initialization: DHW (05), metrics (06), bleaching (08), figure (09)
# Usage: sbatch -A bsc32 -q bsc_es submission_scripts/run_forecast_sites.sh <init YYYY-MM> [dGMT end year]
#SBATCH --job-name="fc_sites"
#SBATCH --output=temp/%x_%j.out
#SBATCH --error=temp/%x_%j.err
#SBATCH --cpus-per-task=20
#SBATCH --ntasks=1
#SBATCH --time=02:00:00

module load CONDA-FORGE/miniforge3-23.3.1-1
eval "$(conda shell.bash hook)"
conda activate climate
set -e
init=$1
endyr=${2:-2024}
python -u -W ignore 05_forecast_cf_DHW.py $init $endyr
src=$(python -c "import importlib; print(importlib.import_module('04_preinit_obs').PREINIT_SOURCE)")
tag=${init}_dGMT${endyr}_${src}
mkdir -p figs
python -u -W ignore 06_attribution_metrics.py DHW_sites_${tag}.nc
python -u -W ignore 08_forecast_bleaching.py DHW_sites_${tag}.nc
python -u -W ignore 09_plot_timeseries.py ${tag}
