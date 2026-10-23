import numpy as np
import pandas as pd
import xarray as xr
import os
import sys
from coracle_utils import *

#Central and block-bootstrap GMT-regression slopes of daily hotspots for the forecast locations of
#one parquet part, as 03_bootstrap_slopes.py (Coracle 07 recipe: 1985-2024, width-2 year blocks
#resampled jointly for hotspots and GMT). The same seed in every part gives the same resampled
#years everywhere, so samples are spatially coherent across parts. Locations with any missing
#hotspot are dropped (as Coracle sites).
#Usage: python 18_bootstrap_slopes_pixels.py <part> [N samples, default 100] [seed, default 0]

part=int(sys.argv[1])
N=int(sys.argv[2]) if len(sys.argv)>2 else 100
seed=int(sys.argv[3]) if len(sys.argv)>3 else 0
W=2

P=pd.read_csv("data/pixel_map.csv")
ids=P.coord_id.values[P.part==part]

#ERA5-based global temperatures, 9 year smoothing with reflecting boundaries
GMT=smooth_GMT(xr.open_dataset(CORACLE_DIR + "ERA5_GMT.nc")["GMT"])

#Hotspots 1985-2024 for this part's locations
SST=xr.concat([xr.open_dataarray(PIXEL_DIR + "hotspot_" + str(y) + ".nc").sel(coord_id=ids) for y in range(1985,2025)],dim="time")
nan_any=SST.isnull().any("time")
print("Part " + str(part) + ": " + str(len(ids)) + " locations, " + str(int(nan_any.sum())) + " dropped for missing hotspots")
SST=SST.sel(coord_id=~nan_any)

#Each day of the year separately; leap days dropped (forecast scripts use the day 365 slope for day 366)
SST=SST.assign_coords(year=SST.time.dt.year,dayofyear=SST.time.dt.dayofyear)
SST=SST.groupby("year").map(lambda x: x.groupby("dayofyear").first())
SST=SST.sel(dayofyear=slice(1,365)).transpose("year","dayofyear","coord_id")
SST=SST.stack(z=("dayofyear","coord_id"))
GMT=GMT[GMT.year.isin(SST.year)]

[R2,intercept,slope,resids]=lin_reg_2D(GMT.values,SST.values)
central=xr.DataArray(slope.astype(np.float32),dims="z",coords={"z":SST.z}).unstack("z").rename("slope")

comb=np.concatenate((SST.values,GMT.values[:,np.newaxis]),axis=1)
del SST
np.random.seed(seed)
samples=np.empty((N,comb.shape[1]-1),dtype=np.float32)
for n in range(N):
	comb_s=block_resample(comb.T,W).T
	[R2,intercept,slope,resids]=lin_reg_2D(comb_s[:,-1],comb_s[:,:-1])
	samples[n]=slope
	if n%10==9:
		print("Done " + str(n+1) + "/" + str(N))

out=xr.DataArray(samples,dims=("sample","z"),coords={"sample":np.arange(N),"z":central.stack(z=("dayofyear","coord_id")).z}).unstack("z")
out=out.transpose("sample","dayofyear","coord_id").rename("slope")
out.attrs={"block_width":W,"seed":seed,"years":"1985-2024","GMT":"ERA5, 9-yr reflected smoothing","part":part}
print("Bootstrap mean vs central slopes, max abs diff: " + str(float(abs(out.mean("sample")-central.transpose("dayofyear","coord_id")).max())))
print("Median slope: " + str(float(central.median())) + ", median bootstrap SD: " + str(float(out.std("sample").median())))
central.to_netcdf(PIXEL_DIR + "slopes_central_part" + str(part) + ".nc")
out.to_netcdf(PIXEL_DIR + "slopes_boot_N" + str(N) + "_seed" + str(seed) + "_part" + str(part) + ".nc")
