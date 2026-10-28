import os
import hashlib

#SHA-256 of the derived data files (gitignored, regenerable from 01-05; 05 runs on the HPC) -> checksums.sha256
#(tracked), so that a rerun can be checked with `sha256sum -c checksums.sha256` from inside gbr_external/.
#Run from inside gbr_external/ after 01-05.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
files=["data/raw/download_log.csv","data/gbr_bleaching_harmonised.csv","data/sources.csv","data/gbr_overlap_summary.csv",
	"data/gbr_overlap_summary_by_source.csv","data/gbr_overlap_pairs.csv","data/coracle_gbr_counts.csv",
	"data/coracle_additions_surveys.csv","data/coracle_additions_dhw.csv","data/harmonised_obs_dhw.csv"]
with open("checksums.sha256","w") as out:
	for f in files:
		out.write(hashlib.sha256(open(f,"rb").read()).hexdigest() + "  " + f + "\n")
print(open("checksums.sha256").read())
