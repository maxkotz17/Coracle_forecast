import sys
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import PIXEL_DIR

#Observed monthly DHW (CoralTemp, 22's obs_dhw_monthly_part<k>.nc: monthly max of daily DHW) at all forecast locations for
#the May - April windows of past El Nino onsets (user 2026-11-05: compare the 2026/27 forecast with the observed development
#of earlier events; input of 89). Window start years as arguments (default 1997 2009 2015 2023 2024 2025 2026: May of the year to
#April of the next; months not yet observed are skipped).
#Output: OUT_DIR/obs_dhw_nino_windows.parquet (coord_id, month, dhw); copy to data/. Light (~1 min), runs on a login node.
#Usage: python 88_obs_nino_dhw.py [years ...]

years=[int(a) for a in sys.argv[1:]] or [1997,2009,2015,2023,2024,2025,2026]
months=pd.DatetimeIndex(sorted(set().union(*[pd.date_range(str(y) + "-05-01",str(y+1) + "-04-01",freq="MS") for y in years])))
out=[]
for p in range(1,9):
	D=xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs
	m=months[months.isin(D.month.values)]
	X=D.sel(month=m).load().to_dataframe(name="dhw").reset_index()
	out.append(X)
	print("Part",p,len(X),flush=True)
X=pd.concat(out,ignore_index=True)
X["dhw"]=X.dhw.astype(np.float32)
missing=months[~months.isin(X.month.unique())]
print("Months missing (not yet observed):",[str(x.date()) for x in missing])
X.to_parquet(PIXEL_DIR + "../obs_dhw_nino_windows.parquet",index=False)
print("Saved",PIXEL_DIR + "../obs_dhw_nino_windows.parquet",len(X))
