#!/bin/bash
# Historical daily hotspots at all forecast locations for one year
# Usage: sbatch -A bsc32 -q bsc_es submission_scripts/run_17_extract_pixels.sh <year>
#SBATCH --job-name="hs_pix"
#SBATCH --output=temp/%x_%j.out
#SBATCH --error=temp/%x_%j.err
#SBATCH --cpus-per-task=2
#SBATCH --ntasks=1
#SBATCH --time=00:30:00

module load CONDA-FORGE/miniforge3-23.3.1-1
eval "$(conda shell.bash hook)"
conda activate climate
python -u -W ignore 17_extract_hotspot_pixels.py $1
