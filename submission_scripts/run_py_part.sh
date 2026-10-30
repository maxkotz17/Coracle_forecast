#!/bin/bash
# Run a python script with its arguments (e.g. a parquet part, or <tag> <spec>) in the climate env
# Usage: sbatch -A bsc32 -q bsc_es -J <name> submission_scripts/run_py_part.sh <script.py> <arg> [<arg> ...]
#SBATCH --output=temp/%x_%j.out
#SBATCH --error=temp/%x_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --time=01:00:00

module load CONDA-FORGE/miniforge3-23.3.1-1
eval "$(conda shell.bash hook)"
conda activate climate
python -u -W ignore $1 "${@:2}"
