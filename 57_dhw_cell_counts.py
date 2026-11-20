import numpy as np
import pandas as pd
import xarray as xr
import pyarrow.dataset as ds
import os
import sys
from coracle_utils import *

#Cell-level forecast member counts (inputs of 76 and 79): for every initialization of one year, lead month 1-7 and
#forecast location (the 73,064 cells of 22/23, same order), the number of members 0-24 with forecast DHW (monthly max)
#>= 4 and >= 8 (255 = missing: fewer than 25 members or any NaN). Forecast DHW read as in 23_hindcast_counts.py.
#Output: OUT_DIR/skill/cell_counts/cell_counts<4|8>_<year>.npz (inits, counts (init, lead, cell) uint8, coord_id).
#Usage: python 57_dhw_cell_counts.py <year> [fit=<end year>] (HPC, one job per year, as 23). fit=<end>: the expanding-window
#bias adjustment fit_2002-<end> (coracle_utils.dhw_dir; past-only validation 104) -> OUT_DIR/skill/expanding/fit_2002-<end>/cell_counts/;
#fit=l5yo: leave-5-years-out bias adjustment -> OUT_DIR/skill/l5yo/cell_counts/

year=int(sys.argv[1])
fit=fit_arg(sys.argv[2:])
DDIR=dhw_dir(fit)
inits=pd.period_range(str(year) + "-01",str(year) + "-12",freq="M")
ids=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").coord_id for p in range(1,9)],dim="coord_id").values
available=set(f.split("=")[1] for f in os.listdir(DDIR))
out=OUT_DIR + "skill/" + skill_sub(fit) + "cell_counts/"
os.makedirs(out,exist_ok=True)
done,counts=[],{4:[],8:[]}
for init in inits:
	if init.strftime("%Y-%m") not in available:
		continue
	F=ds.dataset(DDIR + "initialization=" + init.strftime("%Y-%m")).to_table(
		columns=["coord_id","member","lead_month","dhw"],filter=ds.field("member")<=24).to_pandas()
	cols=np.searchsorted(ids,F.coord_id.values)
	keep=cols<len(ids)
	keep[keep]=ids[cols[keep]]==F.coord_id.values[keep]
	A=np.full((25,7,len(ids)),np.nan,dtype=np.float32)
	A[F.member.values[keep],F.lead_month.values[keep]-1,cols[keep]]=F.dhw.values[keep]
	del F
	miss=~np.isfinite(A).all(0)
	for t in counts:
		c=(A>=t).sum(0).astype(np.uint8)
		c[miss]=255
		counts[t].append(c)
	done.append(init.strftime("%Y-%m"))
	print(init.strftime("%Y-%m") + " done",flush=True)
for t,c in counts.items():
	np.savez_compressed(out + "cell_counts" + str(t) + "_" + str(year) + ".npz",inits=np.array(done),counts=np.stack(c),coord_id=ids)
print("Saved " + str(len(done)) + " initializations")
