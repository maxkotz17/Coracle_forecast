import os
import sys
import numpy as np
import pandas as pd
import xarray as xr

#Observed monthly DHW (22_obs_dhw_pixels.py) of the survey month at each survey's forecast location (coord_id of 01), as
#the other additions (hawaii_external/03). Run on the HPC from inside mermaid_topup/ after copying
#data/fiji_additions_surveys.csv there; the DHW column is added in place; copy the file back.
#Post-peak rule of ../additions_utils.py (user 2026-10-30): lags -6..-1, post_peak = maximum DHW of the previous 6 months
#>= 4 and DHW below half of it; keep = not post-peak (the sites are Coracle sites with other surveys).

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from coracle_utils import PIXEL_DIR
from additions_utils import PEAK_LAGS,peak6,post_peak

O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")
months=pd.DatetimeIndex(O.month.values).to_period("M")
f="data/fiji_additions_surveys.csv"
S=pd.read_csv(f)
ic=O.get_index("coord_id").get_indexer(S.coord_id)
t=pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M")
for lag in [0]+PEAK_LAGS:
	it=months.get_indexer(t+lag)
	ok=(ic>=0)&(it>=0)
	c="DHW" if lag==0 else "dhw_lag" + str(lag)
	S[c]=np.nan
	S.loc[ok,c]=O.values[it[ok],ic[ok]]
S["peak6"]=peak6(S)
S["post_peak"]=post_peak(S.DHW,S.peak6)
S["keep"]=~S.post_peak
S.to_csv(f,index=False)
print(S[["Site_ID","Date_Year","Date_Month","Percent_Bleached","DHW","peak6","post_peak"]].to_string())
