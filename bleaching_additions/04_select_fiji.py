import os
import sys
import json
import urllib.request
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

#MERMAID Fiji bleaching surveys (colonies_bleached protocol, public summaries via api.datamermaid.org) that are not in the
#Coracle file (the 2026 surveys of "2023-on Fiji GCRMN sites") at sites already in the Coracle panel (user 2026-10-30):
#they extend existing repeat sites. Site_ID = the Coracle Site_ID at the same position (within 0.1 km); % bleached =
#percent_bleached_avg (MERMAID; pale reported separately, as the Coracle MERMAID records). Surveys after HINDCAST_END
#(2026-04; observed DHW not available) are dropped. coord_id from data/sites_map.csv.
#The API response is cached in data/fiji/raw/ (first download 2026-11-09; the original selection of 2026-10-30 was made from
#the live API) and re-read on later runs; --force downloads it again.
#Output: data/fiji/fiji_surveys.csv (observed DHW, post-peak flag and keep from 06 on the HPC).
#Usage: python 04_select_fiji.py [--force]

os.chdir(os.path.dirname(os.path.abspath(__file__)))
URL="https://api.datamermaid.org/v1/summarysampleevents/?country_name=Fiji&limit=2000"
RAW="data/fiji/raw/mermaid_fiji_summarysampleevents.json"
if "--force" in sys.argv or not os.path.exists(RAW):
	os.makedirs(os.path.dirname(RAW),exist_ok=True)
	open(RAW,"wb").write(urllib.request.urlopen(URL,timeout=120).read())
	print("Downloaded",URL,"->",RAW)
d=json.load(open(RAW))
rows=[]
for x in d["results"]:
	p=(x.get("protocols") or {}).get("colonies_bleached")
	if p and p.get("percent_bleached_avg") is not None:
		rows.append(dict(lat=x["latitude"],lon=x["longitude"],date=pd.to_datetime(x["sample_date"]),site_name=x.get("site_name"),
			project=x.get("project_name"),Percent_Bleached=p["percent_bleached_avg"],pct_pale=p.get("percent_pale_avg")))
M=pd.DataFrame(rows)
C=pd.read_csv("../../Coracle/bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv",low_memory=False)
C=C[(C.Bleaching_Level=="Population")&(C.Country_Name=="Fiji")]
key=set(zip(C.Latitude_Degrees.round(3),C.Longitude_Degrees.round(3),C.Date_Year.astype(int),C.Date_Month.astype(int)))
M=M[[(round(r.lat,3),round(r.lon,3),r.date.year,r.date.month) not in key for r in M.itertuples()]]
S=C.groupby("Site_ID")[["Latitude_Degrees","Longitude_Degrees","Ecoregion_Name","Realm_Name"]].first()
xy=lambda la,lo:np.c_[la*111.2,lo*111.2*np.cos(np.deg2rad(la))]
km,i=cKDTree(xy(S.Latitude_Degrees.values,S.Longitude_Degrees.values)).query(xy(M.lat.values,M.lon.values))
M=M.assign(Site_ID=S.index.values[i],km=km)
M=M[(M.km<=0.1)&(M.date<pd.Timestamp("2026-05-01"))]
#Surveys already in Coracle under the matched Site_ID (same year and month; coordinates may differ in rounding)
have=set(zip(C.Site_ID.astype(int),C.Date_Year.astype(int),C.Date_Month.astype(int)))
M=M[[(int(s),r.date.year,r.date.month) not in have for s,r in zip(M.Site_ID,M.itertuples())]]
sm=pd.read_csv("../data/sites_map.csv").set_index("Site_ID")
out=pd.DataFrame(dict(Site_ID=M.Site_ID.astype(int),Latitude_Degrees=M.lat,Longitude_Degrees=M.lon,Date_Year=M.date.dt.year,
	Date_Month=M.date.dt.month,Percent_Bleached=M.Percent_Bleached,Ecoregion_Name=M.Site_ID.map(S.Ecoregion_Name),
	Realm_Name=M.Site_ID.map(S.Realm_Name).fillna("Central Indo-Pacific"),coord_id=M.Site_ID.map(sm.coord_id),site_name=M.site_name,project=M.project))
out.to_csv("data/fiji/fiji_surveys.csv",index=False)
print(out.to_string())
