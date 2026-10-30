import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

#GCBE3 observations (01) in the NW Pacific impact region (63: South China Sea, South Kuroshio, Tropical NW Pacific,
#Warm Temperate NW Pacific) in one table, as hawaii_external/02 (user decisions 2026-10-30):
# - % bleached: numeric PERCENT_BLEACHED only (% of coral area or of colonies, incl. paling); range / category values
#   ("1-10", ">60", "Medium_(10-50)", ...) are dropped, as the binned Hawaii data
# - region: impact region of the nearest forecast location (data/location_regions.csv, data/impact_regions.csv)
# - programme: data source (SOURCE), shortened
# - overlap with Coracle: literal copies of Coracle Population surveys (same year-month, within 5 km, identical %)
#   are flagged in_coracle and not used (gbr_external overlap policy); other nearby surveys are separate observations
#Output: data/gcbe3_nwp_harmonised.csv. Run locally from inside nwpacific_external/ after 01.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
D=pd.read_csv("data/raw/gcbe3.csv",low_memory=False)
for c in ["LATITUDE","LONGITUDE"]:
	D[c]=pd.to_numeric(D[c].astype(str).str.replace("\xa0","").str.strip(),errors="coerce")
D=D.dropna(subset=["LATITUDE","LONGITUDE"])
L=pd.read_csv("../data/location_regions.csv")
ir=pd.read_csv("../data/impact_regions.csv").set_index("ECOREGION")
xy=lambda la,lo:np.c_[la*111.2,(lo%360)*111.2*np.cos(np.deg2rad(la))]
km,i=cKDTree(xy(L.lat.values,L.lon.values)).query(xy(D.LATITUDE.values,D.LONGITUDE.values))
D["meow_ecoregion"]=L.ECOREGION.values[i]
D["impact_region"]=D.meow_ecoregion.map(ir.impact_region)
D=D[D.impact_region=="NW_Pacific"].copy()
D["pct_bleached"]=pd.to_numeric(D.PERCENT_BLEACHED,errors="coerce")
print("NW Pacific rows:",len(D),"; numeric %:",int(D.pct_bleached.notna().sum()),"; dropped (ranges / categories / missing):",int(D.pct_bleached.isna().sum()))
D=D[D.pct_bleached.notna()&D.pct_bleached.between(0,100)]
day=pd.to_numeric(D.DATE,errors="coerce")
H=pd.DataFrame(dict(source_id="gcbe3_" + D.DATA_ID.astype(str),year=D.YEAR.astype(int),month=D.MONTH.astype(int),day=day,
	lat=D.LATITUDE,lon=D.LONGITUDE,depth_m=D.MAX_DEPTH,country=D.COUNTRY,location=D.LOCATION,site_name=D.SITE_NAME,
	programme=D.SOURCE.astype(str).str.split(r"[,\n(]").str[0].str.strip().str[:60],source=D.SOURCE.astype(str).str.strip(),
	qa_code=D.QA_CODE,pct_bleached=D.pct_bleached,meow_ecoregion=D.meow_ecoregion,gcbe3_obs_timing=D.OBS_TIMING))

#Literal copies of Coracle surveys
C=pd.read_csv("../../Coracle/bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv",low_memory=False,
	usecols=["Latitude_Degrees","Longitude_Degrees","Date_Year","Date_Month","Percent_Bleached","Bleaching_Level"])
C=C[(C.Bleaching_Level=="Population")&C.Latitude_Degrees.notna()]
t=cKDTree(xy(C.Latitude_Degrees.values,C.Longitude_Degrees.values))
H["in_coracle"]=False
for k,p in enumerate(t.query_ball_point(xy(H.lat.values,H.lon.values),5)):
	if p:
		c=C.iloc[p]
		r=H.iloc[k]
		H.iloc[k,H.columns.get_loc("in_coracle")]=bool(((c.Date_Year==r.year)&(c.Date_Month==r.month)&(c.Percent_Bleached.round(1)==round(r.pct_bleached,1))).any())
print("Literal copies of Coracle surveys:",int(H.in_coracle.sum()))
H.to_csv("data/gcbe3_nwp_harmonised.csv",index=False)
print(H[~H.in_coracle].groupby(["country","year"]).agg(n=("pct_bleached","size"),pct=("pct_bleached","mean")).round(1).to_string())
print(H[~H.in_coracle].programme.value_counts().to_string())
print("Saved data/gcbe3_nwp_harmonised.csv")
