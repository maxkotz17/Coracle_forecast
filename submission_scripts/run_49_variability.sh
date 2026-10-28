#!/bin/bash
# Hindcast SST interannual variability for one parquet part (49_hindcast_sst_variability.py)
# Usage: sbatch -A bsc32 -q bsc_es submission_scripts/run_49_variability.sh <part 1-8>
#SBATCH --job-name="sstvar"
#SBATCH --output=temp/%x_%j.out
#SBATCH --error=temp/%x_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --ntasks=1
#SBATCH --time=02:00:00

module load CONDA-FORGE/miniforge3-23.3.1-1
eval "$(conda shell.bash hook)"
conda activate climate
python -u -W ignore 49_hindcast_sst_variability.py $1
