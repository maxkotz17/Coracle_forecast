#!/bin/bash
# Forecast factual/counterfactual DHW (05) for the forecast locations of one parquet part
# Usage: sbatch -A bsc32 -q bsc_es submission_scripts/run_forecast_pixels.sh <init YYYY-MM> <part> [dGMT end year]
# After all 8 parts: python 19_pixels_aggregate.py <tag>
#SBATCH --job-name="fc_pix"
#SBATCH --output=temp/%x_%j.out
#SBATCH --error=temp/%x_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --time=01:00:00

module load CONDA-FORGE/miniforge3-23.3.1-1
eval "$(conda shell.bash hook)"
conda activate climate
python -u -W ignore 05_forecast_cf_DHW.py $1 ${3:-2025} pixels$2
