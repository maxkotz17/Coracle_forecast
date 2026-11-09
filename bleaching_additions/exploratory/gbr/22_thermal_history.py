import os
import sys
import numpy as np
import pandas as pd
import xarray as xr

#Plan Stage 2a follow-up: thermal history as the DHW interaction. Coracle's site variables (Coracle
#08_additional_DHW_variables.py): DHW_1985-2005_std = SD over the monthly DHW of 1985-2004 (time < 2005),
#hotspot_1985-2005_std = SD over the daily hotspot (SST - MMM) of 1985-2004; xarray std (ddof 0). Here at forecast
#locations: monthly maximum DHW from 22_obs_dhw_pixels.py and daily hotspots from 17_extract_hotspot_pixels.py, for the
#locations of the new GBR surveys (04, coord_id) and of the Coracle sites (../data/sites_map.csv, to check against the
#extravars values).
#Output: data/thermal_history.csv (coord_id, dhw_std, hotspot_std). Run on the HPC from inside gbr_external/ (SLURM,
#2 CPUs / 30 min) after copying data/coracle_additions_surveys.csv there; copy the output back.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"../../..")
from coracle_utils import PIXEL_DIR

ids=np.union1d(pd.read_csv("../../data/gbr/coracle_additions_surveys.csv").coord_id.unique(),pd.read_csv("../../../data/sites_map.csv").coord_id.unique())

#Monthly DHW
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")
O=O.sel(coord_id=np.intersect1d(ids,O.coord_id.values))
O=O.isel(month=np.flatnonzero(pd.DatetimeIndex(O.month.values).year<2005)).load()
dhw_std=O.std("month").to_series().rename("dhw_std")

#Daily hotspot: running sums over the yearly files (load each file, then select; see CLAUDE.md gotchas)
s=0.0
ss=0.0
n=0
for y in range(1985,2005):
	h=xr.open_dataarray(PIXEL_DIR + "hotspot_" + str(y) + ".nc").load().sel(coord_id=ids)
	v=h.transpose("coord_id",...).values.astype(np.float64)
	s=s+np.nansum(v,axis=1)
	ss=ss+np.nansum(v**2,axis=1)
	n=n+np.isfinite(v).sum(axis=1)
	print(y,flush=True)
mean=s/np.maximum(n,1)
hot_std=pd.Series(np.sqrt(np.maximum(ss/np.maximum(n,1)-mean**2,0)),index=ids,name="hotspot_std")
hot_std[n==0]=np.nan

out=pd.concat([dhw_std,hot_std],axis=1).rename_axis("coord_id").reset_index()
out.to_csv("data/thermal_history.csv",index=False)
print(out.describe())
