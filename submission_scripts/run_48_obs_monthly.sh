#!/bin/bash
# Observed monthly-mean hotspots at all forecast locations (48_obs_hotspot_monthly.py)
# Usage: sbatch -A bsc32 -q bsc_es submission_scripts/run_48_obs_monthly.sh
#SBATCH --job-name="obsmon"
#SBATCH --output=temp/%x_%j.out
#SBATCH --error=temp/%x_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --time=00:30:00

module load CONDA-FORGE/miniforge3-23.3.1-1
eval "$(conda shell.bash hook)"
conda activate climate
python -u -W ignore 48_obs_hotspot_monthly.py
