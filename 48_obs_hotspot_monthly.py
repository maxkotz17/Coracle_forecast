import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

#Observed CoralTemp monthly-mean hotspot (SST - MMM) at all forecast locations, 1985-2024, from the daily files of
#17_extract_hotspot_pixels.py. Monthly-mean hotspot anomalies equal monthly-mean SST anomalies (MMM is constant per
#location). Used by 49/50 (East Africa diagnostics: climatology, past El Nino anomalies, observed interannual SD).
#Output: PIXEL_DIR/obs_hotspot_monthly_1985_2024.nc (year, month, coord_id). Run on the HPC (SLURM).

years=range(1985,2025)
out=[]
for y in years:
	with xr.open_dataset(PIXEL_DIR + "hotspot_" + str(y) + ".nc") as x:
		h=x.hotspot.load()
	m=h.groupby("time.month").mean("time")
	out.append(m.expand_dims(year=[y]))
	print(y,"done",flush=True)
H=xr.concat(out,dim="year").astype(np.float32).rename("hotspot")
H.to_netcdf(PIXEL_DIR + "obs_hotspot_monthly_1985_2024.nc")
print("Saved obs_hotspot_monthly_1985_2024.nc",dict(H.sizes))
