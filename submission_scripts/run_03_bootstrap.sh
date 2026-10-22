#!/bin/bash
# Block-bootstrap GMT-regression slopes at the Coracle sites (100 samples)
#SBATCH --job-name="boot_slopes"
#SBATCH --output=temp/%x_%j.out
#SBATCH --error=temp/%x_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --ntasks=1
#SBATCH --time=01:00:00

module load CONDA-FORGE/miniforge3-23.3.1-1
eval "$(conda shell.bash hook)"
conda activate climate
python -u -W ignore 03_bootstrap_slopes.py 100 0
