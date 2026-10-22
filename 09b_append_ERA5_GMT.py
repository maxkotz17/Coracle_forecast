import numpy as np
import xarray as xr
import glob
import os
from coracle_utils import *

#Extend Coracle's ERA5 GMT (1940-2024, identical to 09_calc_ERA5_GMT.py output) with later complete
#years, using the same cos(lat)-weighted annual mean of daily ERA5 tas as 09_calc_ERA5_GMT.py

varn="tas"
path="/esarchive/recon/ecmwf/era5/daily_mean/tas_f1h-r1440x721cds/"
abs0=273.15

GMT=xr.open_dataset(CORACLE_DIR + "ERA5_GMT.nc").GMT.load()
yr=int(GMT.year.max())+1
while len(glob.glob(path + varn + "_" + str(yr) + "*.nc"))==12:
	files=np.sort(glob.glob(path + varn + "_" + str(yr) + "*.nc"))
	gmt=[]
	for filen in files:
		with xr.open_dataset(filen) as x:
			tas=x[varn]-abs0
			weights=np.cos(np.deg2rad(tas.lat))
			gmt.append(tas.weighted(weights).mean(("lon","lat")).load())
	gmt=xr.concat(gmt,dim="time",coords="minimal",compat="override")
	metric=gmt.groupby(gmt.time.dt.year).mean().rename("GMT").reset_coords(drop=True)
	GMT=xr.concat((GMT,metric),dim="year")
	print(str(yr) + ": " + str(round(float(metric[0]),3)))
	yr+=1

os.makedirs("GMT_data",exist_ok=True)
GMT.to_netcdf("GMT_data/ERA5_tas.nc")
print(GMT.year.values[[0,-1]])
