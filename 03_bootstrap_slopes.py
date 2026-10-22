import numpy as np
import pandas as pd
import xarray as xr
import os
import sys
from coracle_utils import *

#Block-bootstrap samples of the GMT-regression slopes of daily hotspots at the Coracle sites,
#with the data preparation and resampling of Coracle 07_counterfactual_DHWs_source.py
#(width-2 year blocks resampled jointly for SST and GMT, 1985-2024)
#Usage: python 03_bootstrap_slopes.py [N samples, default 100] [seed, default 0]

N=int(sys.argv[1]) if len(sys.argv)>1 else 100
seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
W=2

#ERA5-based global temperatures, 9 year smoothing with reflecting boundaries
GMT=smooth_GMT(xr.open_dataset(CORACLE_DIR + "ERA5_GMT.nc")["GMT"])

#Load SST data
SST=xr.open_dataset("/esarchive/Coracle/climate_data/SITESFILLEDmm_hotspot_1985-2025.nc").hotspot
#Drop Sites with nans
SST=SST.dropna(dim="Site_ID",how="any")

#Reshape for processing each day of the year separately
SST=SST.assign_coords(year=SST.time.dt.year,dayofyear=SST.time.dt.dayofyear)
SST=SST.groupby("year").map(lambda x: x.groupby("dayofyear").first())

#Leap days dropped here; the forecast scripts use the day 365 slope for day 366
SST=SST[:,:,:-1]

#Stack non "year" dimensions, common years
SST=SST.stack(z=("dayofyear","Site_ID"))
SST=SST[:-1,:]
GMT=GMT[GMT.year.isin(SST.year)]
print("Years " + str(int(SST.year[0])) + "-" + str(int(SST.year[-1])) + ", " + str(SST.shape[1]) + " site-days")

#Central estimate, check against Coracle slopes
[R2,intercept,slope,resids]=lin_reg_2D(GMT.values,SST.values)
central=xr.DataArray(slope,dims="z",coords={"z":SST.z}).unstack("z")
ref=xr.open_dataset(SLOPES_FILE).slope.sel(Site_ID=central.Site_ID)
print("Max abs diff of central slopes vs " + SLOPES_FILE + ": " + str(float(abs(central-ref).max())))

#Combine GMT and SST for blockbootstrapping
comb=np.concatenate((SST.values,GMT.values[:,np.newaxis]),axis=1)
np.random.seed(seed)
samples=np.empty((N,SST.shape[1]),dtype=np.float32)
for n in range(N):
	comb_s=block_resample(comb.T,W).T
	[R2,intercept,slope,resids]=lin_reg_2D(comb_s[:,-1],comb_s[:,:-1])
	samples[n]=slope
	if n%10==9:
		print("Done " + str(n+1) + "/" + str(N))

out=xr.DataArray(samples,dims=("sample","z"),coords={"sample":np.arange(N),"z":SST.z}).unstack("z")
out=out.transpose("sample","dayofyear","Site_ID").rename("slope")
out.attrs={"block_width":W,"seed":seed,"years":"1985-2024","GMT":"ERA5, 9-yr reflected smoothing"}
print("Bootstrap mean vs central slopes, max abs diff: " + str(float(abs(out.mean("sample")-central).max())))
print("Median bootstrap SD of slopes: " + str(float(out.std("sample").median())))
os.makedirs(OUT_DIR,exist_ok=True)
out.to_netcdf(OUT_DIR + "slopes_boot_N" + str(N) + "_seed" + str(seed) + ".nc")
