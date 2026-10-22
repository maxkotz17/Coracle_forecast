import numpy as np
import pandas as pd
import xarray as xr
import os
from coracle_utils import *

#Fixed-GMT counterfactual for the forecasts: remove the current (end of observational period)
#smoothed GMT anomaly relative to 1940-1969, as in Coracle's basic counterfactual (07)

GMT_old=xr.open_dataset(CORACLE_DIR + "ERA5_GMT.nc").GMT
if os.path.exists("GMT_data/ERA5_tas.nc"):
	GMT=xr.open_dataset("GMT_data/ERA5_tas.nc").GMT
	print("Max abs diff vs Coracle ERA5_GMT.nc (common years):",float(abs(GMT.sel(year=GMT_old.year)-GMT_old).max()))
else:
	#09_calc_ERA5_GMT.py not yet run: Coracle series (to 2024)
	print("GMT_data/ERA5_tas.nc not found, using Coracle ERA5_GMT.nc")
	GMT=GMT_old

GMT_count=GMT[GMT.year<1970].mean()

rows=[]
for endyr in [y for y in [2024,2025] if y<=GMT.year.max()]:
	#Smooth only with data up to the end year, as if it were the end of the record
	GMT_end=smooth_GMT(GMT[GMT.year<=endyr])
	rows.append(dict(end_year=endyr,GMT_raw_anom=float(GMT.sel(year=endyr)-GMT_count),
		dGMT=float(GMT_end[-1]-GMT_count)))
out=pd.DataFrame(rows)
print(out.round(3))
out.to_csv("data/dGMT.csv",index=False)
