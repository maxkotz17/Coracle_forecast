import os
import sys
import numpy as np
import pandas as pd
import xarray as xr

#Observed CoralTemp DHW for the harmonised GCBE3 NW Pacific observations (02), as hawaii_external/03: nearest forecast location
#(data/pixel_map.csv, NW Pacific box) and the monthly maximum DHW of the survey month from the observed monthly DHW at all
#forecast locations (22_obs_dhw_pixels.py), plus lags -3..5 months (dhw_lag<k> = DHW k months after the survey month, to
#check for post-peak surveys).
#Run on the HPC from inside nwpacific_external/ (python env as CLAUDE.md), after copying data/gcbe3_nwp_harmonised.csv there;
#copy data/gcbe3_nwp_obs_dhw.csv back.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from coracle_utils import PIXEL_DIR

O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")
months=pd.DatetimeIndex(O.month.values).to_period("M")
V=O.values

def extract(ic,year,month,lag=0):
	v=np.full(len(ic),np.nan)
	t=pd.PeriodIndex.from_fields(year=year.astype(int),month=month.astype(int),freq="M")
	it=months.get_indexer(t+lag)
	ok=(it>=0)&(ic>=0)
	v[ok]=V[it[ok],ic[ok]]
	return v

H=pd.read_csv("data/gcbe3_nwp_harmonised.csv")
P=pd.read_csv("../data/pixel_map.csv",usecols=["coord_id","coord_lat","coord_lon"])
P=P[P.coord_lat.between(-12,46)&P.coord_lon.between(95,180)]
plon=P.coord_lon.values%360
d=np.hypot((H.lat.values[:,None]-P.coord_lat.values[None,:])*111.2,
	((H.lon.values[:,None]%360)-plon[None,:])*111.2*np.cos(np.deg2rad(H.lat.values[:,None])))
out=H[["source_id"]].copy()
out["coord_id"]=P.coord_id.values[d.argmin(1)]
out["coord_km"]=d.min(1)
ic=O.get_index("coord_id").get_indexer(out.coord_id)
for lag in range(-3,6):
	out["dhw" if lag==0 else "dhw_lag" + str(lag)]=extract(ic,H.year.values,H.month.values,lag)
out.to_csv("data/gcbe3_nwp_obs_dhw.csv",index=False)
print("Rows:",len(out),"; with DHW:",int(out.dhw.notna().sum()),"; nearest location km:",out.coord_km.describe().round(2).to_dict())
print(out.dhw.describe())
print("Saved data/gcbe3_nwp_obs_dhw.csv")
