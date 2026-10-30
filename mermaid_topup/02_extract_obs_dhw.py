import os
import sys
import numpy as np
import pandas as pd
import xarray as xr

#Observed monthly DHW (22_obs_dhw_pixels.py) of the survey month at each survey's forecast location (coord_id of 01), as
#the other additions (hawaii_external/03). Run on the HPC from inside mermaid_topup/ after copying
#data/fiji_additions_surveys.csv there; the DHW column is added in place; copy the file back.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from coracle_utils import PIXEL_DIR

O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")
months=pd.DatetimeIndex(O.month.values).to_period("M")
f="data/fiji_additions_surveys.csv"
S=pd.read_csv(f)
ic=O.get_index("coord_id").get_indexer(S.coord_id)
it=months.get_indexer(pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M"))
ok=(ic>=0)&(it>=0)
S["DHW"]=np.nan
S.loc[ok,"DHW"]=O.values[it[ok],ic[ok]]
S.to_csv(f,index=False)
print(S[["Site_ID","Date_Year","Date_Month","Percent_Bleached","DHW"]].to_string())
