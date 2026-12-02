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
#Usage: python 26_survey_forecast_dhw.py [panel (default) | allpop]
# panel:  impact-model panel, ensemble summaries per survey and lead -> survey_forecast_dhw.csv
# allpop: all population-level surveys (Coracle sites), DHW of every member -> survey_forecast_dhw_allpop.parquet
# v2:     allpop surveys (same survey ids) + the new GBR transect / RHIS / aerial surveys of the new baseline
#         (bleaching_additions/data/additions_surveys.csv, own coord_id; survey ids from 1,000,000) -> surveys_v2.csv,
#         survey_forecast_dhw_v2.parquet, survey_clim_dhw_v2.csv (climatological reference DHW: mean observed monthly DHW
#         of the survey's calendar month 1985-2024 at its forecast location; the allpop file was made ad hoc). Since
#         2026-10-30 also the kept site-months of the other panel additions (same file, as panel_additions.R: Hawaii,
#         NW Pacific, Atlantic, NOAA CRW, Fiji; copy the file to the HPC with the same path; survey ids continue after the GBR
#         surveys), so the validation sample = the benchmark panel (53, data/benchmark_bleaching_panel_v2.csv) without
#         its single-survey sites restriction for Coracle surveys
import sys
mode=sys.argv[1] if len(sys.argv)>1 else "panel"
#coracle (user 2026-11-30, the Coracle attribution as the fixed source of the bleaching data and impact model): the validation sample =
#every survey of ../Coracle/data/benchmark_bleaching_panel_v2.csv (one row per site-month, Coracle's duplicate / post-peak rules and
#exclusions applied, Corals-of-the-World Ecoregion_Name; copied to data/ locally and on the HPC by 109), survey id = row number; written
#with the v2 file names (surveys_v2.csv, survey_forecast_dhw_v2.parquet, survey_clim_dhw_v2.csv), so the validation scripts read it
#unchanged (the 2026-10-30 v2 sample is archived in archive_pre_coracle_2026-11-30/)

if mode=="coracle":
	P=pd.read_csv("data/benchmark_bleaching_panel_v2.csv",low_memory=False)
	P["Date_Month"]=P.Date_Month.astype(int)
	P["Date_Year"]=P.Date_Year.astype(int)
	#the validation scripts add the province themselves and read DHW from the forecast / observed files
	P=P.drop(columns=["region"]).rename(columns={"DHW":"DHW_panel"})
elif mode=="panel":
	P=pd.read_csv(CORACLE_DIR + "bleaching_data_final/Final_Panel_Data_allDHW_01July.csv",low_memory=False)
else:
	P=pd.read_csv(CORACLE_DIR + "bleaching_data_final/Final_Combined_Data_all_levels_01July2026.csv",low_memory=False)
	P.loc[P.Source=="Mermaid","Bleaching_Level"]="Population"
	P=P[(P.Bleaching_Level=="Population")&P.Percent_Bleached.notna()&P.Date_Month.notna()]
	P["Date_Month"]=P.Date_Month.astype(int)
S=pd.read_csv("data/sites_map.csv")[["Site_ID","coord_id"]]
P=P.reset_index().rename(columns={"index":"survey"})
if mode!="coracle":
	P=P.merge(S,on="Site_ID",how="left")
if mode=="v2":
	AD=pd.read_csv("legacy/bleaching_additions/data/additions_surveys.csv",low_memory=False)
	#post-peak rule of bleaching_additions/additions_utils.py (user 2026-10-30): keep
	A=AD[(AD.addition=="gbr")&AD.keep]
	A=A[["Site_ID","Latitude_Degrees","Longitude_Degrees","Date_Year","Date_Month","Date_Day","Percent_Bleached","Ecoregion_Name",
		"Country_Name","Source","Realm_Name","Bleaching_Level","coord_id"]].copy()
	A["Date_Month"]=A.Date_Month.astype(int)
	A["dataset"]="gbr_external"
	#Other panel additions (kept site-months with an observed DHW)
	for k in ["hawaii","nwpacific","atlantic","noaa_crw","fiji"]:
		B=AD[(AD.addition==k)&AD.keep&AD.DHW.notna()]
		B=B.reindex(columns=[c for c in A.columns if c!="dataset"])
		B["Source"]=k
		B["Bleaching_Level"]="Population"
		B["Date_Month"]=B.Date_Month.astype(int)
		B["dataset"]=k
		A=pd.concat([A,B],ignore_index=True)
	A.insert(0,"survey",1000000+np.arange(len(A)))
	print("v2 additions:",A.dataset.value_counts().to_dict())
	P=pd.concat([P,A],ignore_index=True)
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
		if mode=="panel":
			F=F.groupby("coord_id").dhw.agg(fc_mean="mean",fc_median="median",fc_p4=lambda x: (x>=4).mean(),nmem="size").reset_index()
		else:
			F=F.drop(columns="lead_month")
		rows.append(g[["survey","coord_id"]].merge(F,on="coord_id",how="left").assign(lead_month=l,init=key))
	print("lead " + str(l) + " done")
F=pd.concat(rows,ignore_index=True)

#Observed CoralTemp DHW (monthly max) at the forecast location in the survey month
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")
months=pd.DatetimeIndex(O.month.values).to_period("M")
ok=P.coord_id.isin(O.coord_id.values)&P.target.isin(months)
P["obs_cell"]=np.nan
P.loc[ok,"obs_cell"]=O.values[months.get_indexer(P.target[ok]),O.get_index("coord_id").get_indexer(P.coord_id[ok])]

os.makedirs(OUT_DIR + "bleach_validation",exist_ok=True)
if mode=="panel":
	out=P.drop(columns=["init","target"]).merge(F,on=["survey","coord_id"],how="left")
	out.to_csv(OUT_DIR + "bleach_validation/survey_forecast_dhw.csv",index=False)
else:
	#Survey table and member-level forecast DHW separately (long)
	tag="allpop" if mode=="allpop" else "v2"     #coracle: v2 names
	P.drop(columns=["init","target"]).to_csv(OUT_DIR + "bleach_validation/surveys_" + tag + ".csv",index=False)
	F.to_parquet(OUT_DIR + "bleach_validation/survey_forecast_dhw_" + tag + ".parquet",index=False)
	out=F
	if mode in ("v2","coracle"):
		#Climatological reference DHW: calendar-month mean of the observed monthly DHW 1985-2024 at the forecast location
		yr=pd.DatetimeIndex(O.month.values).year
		Oc=O.isel(month=np.flatnonzero((yr>=1985)&(yr<=2024))).load()
		clim=Oc.groupby("month.month").mean()
		ok=P.coord_id.isin(clim.coord_id.values)
		cd=np.full(len(P),np.nan)
		cd[ok.values]=clim.values[P.Date_Month[ok].values-1,clim.get_index("coord_id").get_indexer(P.coord_id[ok])]
		pd.DataFrame(dict(survey=P.survey,clim_dhw=cd)).to_csv(OUT_DIR + "bleach_validation/survey_clim_dhw_v2.csv",index=False)
print("Surveys: " + str(len(P)) + ", with forecast at all leads: " +
	str(int((out.dropna(subset=["fc_mean" if mode=="panel" else "dhw"]).groupby("survey").lead_month.nunique()==7).sum())))
dcol="dhw" if mode=="panel" else "DHW"
if dcol in P:
	print("Correlation database DHW vs observed DHW at forecast cell: " + str(round(P[[dcol,"obs_cell"]].corr().iloc[0,1],3)))
