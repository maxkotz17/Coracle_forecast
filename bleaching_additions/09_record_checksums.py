import os
import glob
import hashlib

#SHA-256 of the raw inputs and the derived data files of the pipeline (gitignored; derived files regenerable with
#run_pipeline.sh, 06 on the HPC) -> checksums.sha256 (tracked). Check a rerun with `sha256sum -c checksums.sha256` from
#inside bleaching_additions/. Run after 08. Raw files of the GBR are covered by data/gbr/raw/download_log.csv (with their
#own checksums, checked by 01_download_gbr.py).

os.chdir(os.path.dirname(os.path.abspath(__file__)))
raw=["data/gbr/raw/download_log.csv","data/noaa_gcbd/Global_Coral_Bleaching_Database.csv"]+sorted(glob.glob("data/hawaii/raw/*.csv"))+\
	["data/nwpacific/raw/gcbe3.csv","data/nwpacific/raw/moni1000/SAN01/results_2003-2017.xlsx","data/nwpacific/raw/moni1000/SAN01/spots.xlsx",
	"data/atlantic/raw/FRRP_TRANSECT_1_2_EXPORT.csv","data/fiji/raw/mermaid_fiji_summarysampleevents.json"]
derived=["data/gbr/gbr_bleaching_harmonised.csv","data/gbr/sources.csv","data/gbr/gbr_overlap_summary.csv",
	"data/gbr/gbr_overlap_summary_by_source.csv","data/gbr/gbr_overlap_pairs.csv","data/gbr/coracle_gbr_counts.csv",
	"data/gbr/coracle_additions_surveys.csv","data/gbr/coracle_additions_dhw.csv","data/gbr/harmonised_obs_dhw.csv",
	"data/hawaii/hcbc_harmonised.csv","data/hawaii/hcbc_obs_dhw.csv","data/hawaii/hawaii_additions_surveys.csv"]+\
	[f for s,p in [("nwpacific","nwp"),("atlantic","atl"),("noaa_crw","noaa")] for f in
	["data/" + s + "/" + p + "_harmonised.csv","data/" + s + "/" + p + "_obs_dhw.csv","data/" + s + "/" + p + "_additions_surveys.csv"]]+\
	["data/fiji/fiji_surveys.csv","data/fiji/fiji_obs_dhw.csv","data/additions_surveys.csv"]
with open("checksums.sha256","w") as out:
	for f in raw + derived:
		out.write(hashlib.sha256(open(f,"rb").read()).hexdigest() + "  " + f + "\n")
print(open("checksums.sha256").read())
