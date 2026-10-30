import os
import sys
import numpy as np
import pandas as pd
import xarray as xr

#Observed CoralTemp DHW for the new GBR surveys (04_coracle_additions.py): monthly maximum DHW in the survey month at
#the nearest forecast location, from the observed monthly DHW at all forecast locations (22_obs_dhw_pixels.py), as for
#the validation surveys in 26_survey_forecast_dhw.py (this reproduces the Coracle panel's dhw: r = 0.999, median
#absolute difference 0 over 6,986 population surveys). Also lags -6..5 months (dhw_lag<k> = DHW k months after the
#survey month).
#additions mode: post-peak rule of ../additions_utils.py (user 2026-10-30 after review_external_additions.txt; all surveys
#outside the Coracle panel): post_peak = maximum DHW of the previous 6 months >= 4 and DHW below half of it; keep = not
#post-peak and >= 2 such site-months at the Site_ID (read by 53, 67 and 26 v2). The documented Keppel 2020 follow-up
#rounds are already excluded in 04.
#Usage: python 05_extract_obs_dhw.py [additions (default) | all]
# additions: surveys of 04 (data/coracle_additions_surveys.csv, coord_id from 04) -> data/coracle_additions_dhw.csv
# all:       every harmonised observation with a position (data/gbr_bleaching_harmonised.csv; nearest forecast location
#            from data/pixel_map.csv, GBR box), for the summary tables of 08 -> data/harmonised_obs_dhw.csv. Rows
#            without a survey month (part of the 1998/2002 aerial scores, JCU 2016 in-water reefs; surveyed Mar/Apr at
#            the bleaching peak) get the January-April maximum of their year (dhw_basis = "Jan-Apr max")
#Run on the HPC from inside gbr_external/ (python env as CLAUDE.md), after copying the input csv to data/ there; copy
#the output back.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from coracle_utils import PIXEL_DIR
from additions_utils import DHW_LAGS,peak6,post_peak

mode=sys.argv[1] if len(sys.argv)>1 else "additions"
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")
months=pd.DatetimeIndex(O.month.values).to_period("M")
V=O.values

def extract(ic,year,month,lag=0):
	ok=(ic>=0)&np.isfinite(year)&np.isfinite(month)
	v=np.full(len(ic),np.nan)
	t=pd.PeriodIndex.from_fields(year=year[ok].astype(int),month=month[ok].astype(int),freq="M")
	it=months.get_indexer(t+lag)
	sel=np.flatnonzero(ok)[it>=0]
	v[sel]=V[it[it>=0],ic[sel]]
	return v

if mode=="additions":
	S=pd.read_csv("data/coracle_additions_surveys.csv")
	ic=O.get_index("coord_id").get_indexer(S.coord_id)
	out=S[["Site_ID","source_id","coord_id","Date_Year","Date_Month"]].copy()
	for lag in DHW_LAGS:
		out["dhw" if lag==0 else "dhw_lag" + str(lag)]=extract(ic,S.Date_Year.values.astype(float),S.Date_Month.values.astype(float),lag)
	out["peak6"]=peak6(out)
	out["post_peak"]=post_peak(out.dhw,out.peak6)
	n=out[~out.post_peak].groupby("Site_ID").size()
	out["keep"]=~out.post_peak&out.Site_ID.map(n).ge(2).fillna(False).values
	print("Post-peak site-months (DHW < half of the 6-month peak >= 4):",int(out.post_peak.sum()),"; kept:",int(out.keep.sum()),"of",len(out))
	outfile="data/coracle_additions_dhw.csv"
else:
	H=pd.read_csv("data/gbr_bleaching_harmonised.csv",low_memory=False,usecols=["source_id","lat","lon","year","month"])
	P=pd.read_csv("../data/pixel_map.csv",usecols=["coord_id","coord_lat","coord_lon"])
	P=P[P.coord_lat.between(-30,-5)&P.coord_lon.between(138,160)]
	out=H[["source_id"]].copy()
	out["coord_id"]=-1
	out["coord_km"]=np.nan
	ok=H.lat.notna().values
	for i in np.array_split(np.flatnonzero(ok),max(1,ok.sum()//2000)):
		d=np.hypot((H.lat.values[i,None]-P.coord_lat.values[None,:])*111.2,
			(H.lon.values[i,None]-P.coord_lon.values[None,:])*111.2*np.cos(np.deg2rad(H.lat.values[i,None])))
		out.loc[out.index[i],"coord_id"]=P.coord_id.values[d.argmin(1)]
		out.loc[out.index[i],"coord_km"]=d.min(1)
	ic=np.where(out.coord_id.values>=0,O.get_index("coord_id").get_indexer(out.coord_id),-1)
	y=H.year.values.astype(float)
	out["dhw"]=extract(ic,y,H.month.values.astype(float))
	out["dhw_basis"]=np.where(H.month.notna(),"survey month","")
	nomonth=H.month.isna().values&np.isfinite(y)
	jan_apr=np.nanmax(np.stack([extract(ic,y,np.full(len(y),m)) for m in range(1,5)]),axis=0)
	out.loc[nomonth,"dhw"]=jan_apr[nomonth]
	out.loc[nomonth,"dhw_basis"]="Jan-Apr max"
	outfile="data/harmonised_obs_dhw.csv"
out.to_csv(outfile,index=False)
print("Rows:",len(out),"; with DHW:",int(out.dhw.notna().sum()))
print(out.dhw.describe())
print("Saved " + outfile)
