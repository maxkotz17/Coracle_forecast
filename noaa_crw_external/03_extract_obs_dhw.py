import os
import sys
import numpy as np
import pandas as pd
import xarray as xr
from scipy.spatial import cKDTree

#Observed CoralTemp DHW for the harmonised NOAA CRW observations (02, all regions), as hawaii_external/03: nearest forecast
#location (data/pixel_map.csv, global, k-d tree) and the monthly maximum DHW of the survey month from the observed monthly
#DHW at all forecast locations (22_obs_dhw_pixels.py), plus lags -6..5 months.
#Run on the HPC from inside noaa_crw_external/ (python env as CLAUDE.md), after copying data/noaa_harmonised.csv there;
#copy data/noaa_obs_dhw.csv back.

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

H=pd.read_csv("data/noaa_harmonised.csv",low_memory=False)
H=H[~H.in_coracle&~H.in_additions].reset_index(drop=True)
P=pd.read_csv("../data/pixel_map.csv",usecols=["coord_id","coord_lat","coord_lon"])
P=P[P.coord_id.isin(O.coord_id.values)]
#3-D unit vectors: exact nearest neighbour on the sphere
uv=lambda la,lo:np.c_[np.cos(np.deg2rad(la))*np.cos(np.deg2rad(lo)),np.cos(np.deg2rad(la))*np.sin(np.deg2rad(lo)),np.sin(np.deg2rad(la))]
d,i=cKDTree(uv(P.coord_lat.values,P.coord_lon.values)).query(uv(H.lat.values,H.lon.values))
out=H[["source_id"]].copy()
out["coord_id"]=P.coord_id.values[i]
out["coord_km"]=2*6371*np.arcsin(np.clip(d/2,0,1))
ic=O.get_index("coord_id").get_indexer(out.coord_id)
for lag in range(-6,6):
	out["dhw" if lag==0 else "dhw_lag" + str(lag)]=extract(ic,H.year.values,H.month.values,lag)
out.to_csv("data/noaa_obs_dhw.csv",index=False)
print("Rows:",len(out),"; with DHW:",int(out.dhw.notna().sum()),"; nearest location km:",out.coord_km.describe().round(2).to_dict())
print("Saved data/noaa_obs_dhw.csv")
