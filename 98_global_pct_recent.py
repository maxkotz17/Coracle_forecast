import numpy as np
import pandas as pd
import xarray as xr
import sys
from coracle_utils import *

#Figure 1a beyond the hindcast period (user 2026-11-11): global % of forecast-province reef cells with forecast "yes" (>= 50%
#of members 0-24 reach the threshold, as 23/24's fc_yes) and with observed exceedance, for every initialisation from START to
#the latest one and lead 1-7, including target months not yet observed (obs_pct NaN). Forecast counts from 57's
#cell_counts<t>_<year>.npz (rerun 57 for the current year after a new initialisation), observed monthly DHW from 22 (rerun after
#new CoralTemp days). Cells: forecast provinces (data/pixel_map.csv), all 25 members valid and, where the target month is
#observed, a valid observation (24 also requires the persistence baseline; overlap months with 24 checked in the output).
#Output: OUT_DIR/skill/global_pct_recent.csv (copy to data/skill/; read by 94 after 24's global_pct_by_init.csv).
#Usage: python 98_global_pct_recent.py [start year, default 2025] (HPC, 2 CPUs, ~2 min)

Y0=int(sys.argv[1]) if len(sys.argv)>1 else 2025
D=OUT_DIR + "skill/"
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs.sel(month=slice(str(Y0),None)).load() for p in range(1,9)],dim="coord_id")
reg=pd.read_csv("data/pixel_map.csv").set_index("coord_id").region
rows=[]
for t in (4,8):
	for y in range(Y0,pd.Period(LATEST_INIT,"M").year+1):
		Z=np.load(D + "cell_counts/cell_counts" + str(t) + "_" + str(y) + ".npz")
		ids=Z["coord_id"]
		inprov=reg.reindex(ids).isin(FORECAST_PROVINCES).values
		ob=O.sel(coord_id=ids)
		for k,init in enumerate(Z["inits"]):
			for l in range(7):
				target=pd.Period(init,"M")+l
				c=Z["counts"][k,l]
				valid=inprov&(c!=255)
				obs_pct=np.nan
				if target.to_timestamp() in ob.month.values:
					o=ob.sel(month=target.to_timestamp()).values
					valid&=np.isfinite(o)
					obs_pct=100*(o[valid]>=t).mean()
				rows.append(dict(init=pd.Period(init,"M").to_timestamp(),lead_month=l+1,target=target.to_timestamp(),threshold=t,
					n=int(valid.sum()),fc_pct=100*(c[valid]>=13).mean(),obs_pct=obs_pct))
		print(t,y,"done",flush=True)
R=pd.DataFrame(rows)
R.to_csv(D + "global_pct_recent.csv",index=False)
G=pd.read_csv(D + "global_pct_by_init.csv",parse_dates=["init","target"])
M=R.merge(G,on=["init","lead_month","threshold"],suffixes=("","_24"))
print("Overlap with 24 (" + str(len(M)) + " rows): max |fc_pct diff|",round((M.fc_pct-M.fc_pct_24).abs().max(),3),
	", max |obs_pct diff|",round((M.obs_pct-M.obs_pct_24).abs().max(),3))
print("Saved",D + "global_pct_recent.csv","; observed to",R.dropna(subset=["obs_pct"]).target.max().date())
