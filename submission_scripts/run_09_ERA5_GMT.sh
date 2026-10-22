#!/bin/bash
# Annual ERA5 GMT 1940-2025 (extends Coracle's ERA5_GMT.nc by 2025)
#SBATCH --job-name="ERA5_GMT"
#SBATCH --output=temp/%x_%j.out
#SBATCH --error=temp/%x_%j.err
#SBATCH --cpus-per-task=10
#SBATCH --ntasks=1
#SBATCH --time=12:00:00

module load CONDA-FORGE/miniforge3-23.3.1-1
eval "$(conda shell.bash hook)"
conda activate climate
mkdir -p GMT_data
python -u -W ignore 09_calc_ERA5_GMT.py
