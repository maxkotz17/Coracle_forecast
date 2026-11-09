#!/bin/bash
# Reproducible pipeline of the bleaching-observation additions to the Coracle panel (README.md).
# Usage (from anywhere; python env with pandas/scipy/requests/openpyxl/geopandas, see requirements.txt):
#   bash bleaching_additions/run_pipeline.sh download   # 01: open-access downloads (skips files already present)
#   bash bleaching_additions/run_pipeline.sh local1     # 02-05: harmonise, GBR overlap and selection, Fiji, NOAA CRW
#   bash bleaching_additions/run_pipeline.sh hpc        # copy inputs to the HPC and submit 06 (observed DHW)
#   bash bleaching_additions/run_pipeline.sh fetch      # copy 06's outputs back (after the job has finished)
#   bash bleaching_additions/run_pipeline.sh local2     # 07-09: additions, combined file, checksums
# User-supplied raw files (not downloadable by script): data/noaa_gcbd/Global_Coral_Bleaching_Database.csv (+ description
# docx; NOAA CRW, Spady et al.), data/nwpacific/raw/moni1000/SAN01/{results_2003-2017,spots}.xlsx (Monitoring Sites 1000,
# SAN01.zip after the site's questionnaire). Then rerun 53 (and 26 v2 on the HPC) to refit with the additions.
set -e
cd "$(dirname "$0")"
HPC=nord4:Coracle_forecast/bleaching_additions
INPUTS="gbr/coracle_additions_surveys.csv gbr/gbr_bleaching_harmonised.csv hawaii/hcbc_harmonised.csv nwpacific/nwp_harmonised.csv
 atlantic/atl_harmonised.csv noaa_crw/noaa_harmonised.csv fiji/fiji_surveys.csv"
OUTPUTS="gbr/coracle_additions_dhw.csv gbr/harmonised_obs_dhw.csv hawaii/hcbc_obs_dhw.csv nwpacific/nwp_obs_dhw.csv
 atlantic/atl_obs_dhw.csv noaa_crw/noaa_obs_dhw.csv fiji/fiji_obs_dhw.csv"
case "$1" in
  download)
    python 01_download_gbr.py; python 01_download_hawaii.py; python 01_download_gcbe3.py; python 01_download_frrp.py ;;
  local1)
    python 02_harmonise_gbr.py; python 02_harmonise_hawaii.py; python 02_harmonise_nwpacific.py; python 02_harmonise_atlantic.py
    python 03_overlap_coracle_gbr.py; python 04_select_gbr.py; python 04_select_fiji.py
    python 05_harmonise_noaa_crw.py ;;
  hpc)
    ssh nord4 "mkdir -p Coracle_forecast/bleaching_additions/data/{gbr,hawaii,nwpacific,atlantic,noaa_crw,fiji}"
    for f in $INPUTS; do scp -q data/$f $HPC/data/$f; done
    ssh nord4 "cd Coracle_forecast && sbatch -A bsc32 -q bsc_es -J addl_dhw --cpus-per-task=4 --time=00:30:00 submission_scripts/run_py_part.sh bleaching_additions/06_extract_obs_dhw.py all gbr_all" ;;
  fetch)
    for f in $OUTPUTS; do scp -q $HPC/data/$f data/$f; done ;;
  local2)
    python 07_additions_hawaii.py
    for s in nwpacific atlantic noaa_crw; do python 07_additions.py $s; done
    python 08_combine.py
    python 09_record_checksums.py
    scp -q data/additions_surveys.csv $HPC/data/additions_surveys.csv ;;     # read by 26 v2 on the HPC
  *) echo "Usage: $0 download|local1|hpc|fetch|local2"; exit 1 ;;
esac
