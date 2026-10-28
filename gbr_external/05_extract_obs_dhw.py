import os
import sys
import numpy as np
import pandas as pd
import xarray as xr

#Observed CoralTemp DHW for the new GBR surveys (04_coracle_additions.py): monthly maximum DHW in the survey month at
#the nearest forecast location, from the observed monthly DHW at all forecast locations (22_obs_dhw_pixels.py), as for
#the validation surveys in 26_survey_forecast_dhw.py (this reproduces the Coracle panel's dhw: r = 0.999, median
#absolute difference 0 over 6,986 population surveys). Also lags -3..5 months as in the panel (dhw_lag<k> = DHW k months
#after the survey month).
#Run on the HPC from inside gbr_external/ (python env as CLAUDE.md), after copying data/coracle_additions_surveys.csv
#there; copy data/coracle_additions_dhw.csv back.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from coracle_utils import PIXEL_DIR

S=pd.read_csv("data/coracle_additions_surveys.csv")
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")
months=pd.DatetimeIndex(O.month.values).to_period("M")
ic=O.get_index("coord_id").get_indexer(S.coord_id)
t=pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M")
V=O.values
out=S[["Site_ID","source_id","coord_id","Date_Year","Date_Month"]].copy()
for lag in range(-3,6):
	it=months.get_indexer(t+lag)
	ok=(ic>=0)&(it>=0)
	v=np.full(len(S),np.nan)
	v[ok]=V[it[ok],ic[ok]]
	out["dhw" if lag==0 else "dhw_lag" + str(lag)]=v
out.to_csv("data/coracle_additions_dhw.csv",index=False)
print("Surveys:",len(out),"; with DHW:",int(out.dhw.notna().sum()),"; locations missing:",int((ic<0).sum()))
print(out.dhw.describe())
print("Saved data/coracle_additions_dhw.csv")
