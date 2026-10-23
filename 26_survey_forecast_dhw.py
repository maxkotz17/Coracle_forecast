import numpy as np
import pandas as pd
import xarray as xr
import pyarrow.dataset as ds
import os
from coracle_utils import *

#Forecast DHW at the bleaching surveys of the impact-model panel (Coracle Final_Panel_Data_allDHW_01July),
#for validating how much of the heat-explained bleaching variation forecasts recover (27_bleaching_r2.R).
#For each survey (site, survey month) and lead l = 1..7: the provided forecast DHW (monthly max) for the
#survey month from the initialization l-1 months earlier, at the site's forecast location; fixed 25-member
#subsample (members 0-24). Also observed CoralTemp DHW at the same location (22_obs_dhw_pixels.py).

P=pd.read_csv(CORACLE_DIR + "bleaching_data_final/Final_Panel_Data_allDHW_01July.csv",low_memory=False)
S=pd.read_csv("data/sites_map.csv")[["Site_ID","coord_id"]]
P=P.reset_index().rename(columns={"index":"survey"}).merge(S,on="Site_ID",how="left")
P["target"]=pd.PeriodIndex(year=P.Date_Year,month=P.Date_Month,freq="M")
available=set(f.split("=")[1] for f in os.listdir(FORECAST_DIR + "dhw"))

rows=[]
for l in range(1,8):
	P["init"]=P.target-(l-1)
	for init,g in P.groupby("init"):
		key=init.strftime("%Y-%m")
		if key not in available:
			continue
		cids=np.unique(g.coord_id.values)
		F=ds.dataset(FORECAST_DIR + "dhw/initialization=" + key).to_table(columns=["coord_id","member","lead_month","dhw"],
			filter=ds.field("coord_id").isin(cids)&(ds.field("lead_month")==l)&(ds.field("member")<=24)).to_pandas()
		F=F.groupby("coord_id").dhw.agg(fc_mean="mean",fc_median="median",fc_p4=lambda x: (x>=4).mean(),nmem="size").reset_index()
		rows.append(g[["survey","coord_id"]].merge(F,on="coord_id",how="left").assign(lead_month=l,init=key))
	print("lead " + str(l) + " done")
F=pd.concat(rows,ignore_index=True)

#Observed CoralTemp DHW (monthly max) at the forecast location in the survey month
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")
months=pd.DatetimeIndex(O.month.values).to_period("M")
ok=P.coord_id.isin(O.coord_id.values)&P.target.isin(months)
P["obs_cell"]=np.nan
P.loc[ok,"obs_cell"]=O.values[months.get_indexer(P.target[ok]),O.get_index("coord_id").get_indexer(P.coord_id[ok])]

out=P.drop(columns=["init","target"]).merge(F,on=["survey","coord_id"],how="left")
os.makedirs(OUT_DIR + "bleach_validation",exist_ok=True)
out.to_csv(OUT_DIR + "bleach_validation/survey_forecast_dhw.csv",index=False)
print("Surveys: " + str(len(P)) + ", with forecast at all leads: " +
	str(int((out.groupby("survey").fc_mean.count()==7).sum())))
print("Correlation panel dhw vs observed DHW at forecast cell: " + str(round(P[["dhw","obs_cell"]].corr().iloc[0,1],3)))
