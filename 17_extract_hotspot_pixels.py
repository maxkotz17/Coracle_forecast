import numpy as np
import pandas as pd
import xarray as xr
import os
import sys
import time
from coracle_utils import *

#Daily CoralTemp hotspots at the CoralTemp cells of all forecast locations (data/pixel_map.csv), for
#one year of the esarchive monthly files: each daily global field is loaded once and the locations
#are taken by array indexing. Output (time, coord_id) float32 per year, for the GMT-regression
#slopes (18_bootstrap_slopes_pixels.py).
#Usage: python 17_extract_hotspot_pixels.py <year> [month, for a timing test]

year=int(sys.argv[1])
months=[int(sys.argv[2])] if len(sys.argv)>2 else range(1,13)
P=pd.read_csv("data/pixel_map.csv")
iy=P.ct_iy.values
ix=P.ct_ix.values

out=[]
times=[]
t0=time.time()
for m in months:
	f=HOTSPOT_OBS_DIR + "hotspot_" + str(year) + str(m).zfill(2) + ".nc"
	#Archive monthly files end in 2025-10 (later days are in the per-day store of 04)
	if not os.path.exists(f):
		print("No archive file for " + str(year) + "-" + str(m).zfill(2) + ", skipped")
		continue
	with xr.open_dataset(f) as x:
		for k in range(x.sizes["time"]):
			out.append(x.hotspot.isel(time=k).values[iy,ix].astype(np.float32))
			times.append(pd.Timestamp(x.time.values[k]).floor("D"))
	print(str(year) + "-" + str(m).zfill(2) + " done, " + str(round(time.time()-t0)) + " s")

h=xr.DataArray(np.stack(out),dims=("time","coord_id"),coords={"time":times,"coord_id":P.coord_id.values},name="hotspot")
print("NaN fraction: " + str(float(h.isnull().mean())) + ", locations with any NaN: " + str(int(h.isnull().any("time").sum())))
os.makedirs(PIXEL_DIR,exist_ok=True)
suffix="" if len(months)==12 else "_m" + str(months[0]).zfill(2)
h.to_netcdf(PIXEL_DIR + "hotspot_" + str(year) + suffix + ".nc")
