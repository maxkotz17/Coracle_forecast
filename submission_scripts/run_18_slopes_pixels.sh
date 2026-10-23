#!/bin/bash
# Bootstrap GMT-regression slopes for the forecast locations of one parquet part
# Usage: sbatch -A bsc32 -q bsc_es submission_scripts/run_18_slopes_pixels.sh <part>
#SBATCH --job-name="slopes_pix"
#SBATCH --output=temp/%x_%j.out
#SBATCH --error=temp/%x_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --time=02:00:00

module load CONDA-FORGE/miniforge3-23.3.1-1
eval "$(conda shell.bash hook)"
conda activate climate
python -u -W ignore 18_bootstrap_slopes_pixels.py $1
