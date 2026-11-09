import os
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

#NW Pacific bleaching observations in one table (coral reef province NW_Pacific of 63: South China Sea, South Kuroshio, Tropical
#NW Pacific, Warm Temperate NW Pacific), as 02_harmonise_hawaii (user decisions 2026-10-30), from two sources:
#A. GCBE3 database (01), 2014-2017
#B. Japan Ministry of the Environment Monitoring Sites 1000 coral reef survey (data/raw/SAN01-1.zip, downloaded by the
#   user from https://www.biodic.go.jp/moni1000/findings/data/index_file_coralreefs.html): 2003-2017, 524 fixed spots,
#   annual spot-check surveys (15 min snorkel / SCUBA, mainly Sep-Dec); % bleached = bleached + bleaching-killed corals as
#   % of corals alive before bleaching (white rate, 白化率全体). Codes for small values are mapped to values ("<1" -> 0.5,
#   "<5" -> 2.5, "1~5" -> 3, ">90" -> 95, "<0.1" -> 0.05; dropping them would remove low values only, i.e. select on the
#   outcome); "-" / empty = not recorded. Cite: data provided by the Monitoring Sites 1000 project (SAN01.zip).
#   The GCBE3 rows of Tadashi Kimura (Monitoring Sites 1000 data) are not used: they duplicate B and the Sekisei Lagoon
#   rows dated Oct-Nov 2015 (93-97% bleached) carry the values of the 2016 surveys (B: 2015 53-66%, 2016 92-100%).
#Both sources:
# - % bleached: numeric PERCENT_BLEACHED only (% of coral area or of colonies, incl. paling); range / category values
#   ("1-10", ">60", "Medium_(10-50)", ...) are dropped, as the binned Hawaii data
# - region: coral reef province of the nearest forecast location (data/location_regions.csv, data/impact_regions.csv)
# - programme: data source (SOURCE), shortened
# - overlap with Coracle: literal copies of Coracle Population surveys (same year-month, within 5 km, identical %)
#   are flagged in_coracle and not used (GBR overlap policy, exploratory/gbr/README.md); other nearby surveys are separate observations
#Cross-programme literal copies at the same position (double submissions of one survey; additions_utils.py, user
#2026-10-30 after review_external_additions.txt) are flagged xprog_copy and not used.
#Output: data/nwpacific/nwp_harmonised.csv. Run locally after 01_download_gcbe3 (and the user's SAN01-1.zip unzipped
#to data/nwpacific/raw/moni1000/, files renamed results_2003-2017.xlsx and spots.xlsx).

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from additions_utils import cross_programme_copies
D=pd.read_csv("data/nwpacific/raw/gcbe3.csv",low_memory=False)
for c in ["LATITUDE","LONGITUDE"]:
	D[c]=pd.to_numeric(D[c].astype(str).str.replace("\xa0","").str.strip(),errors="coerce")
D=D.dropna(subset=["LATITUDE","LONGITUDE"])
#Latitude sign errors: GCBE3 Bali (Indonesia) sites at +8 deg (Bali lies at 8-9 deg S)
bali=D.LOCATION.astype(str).str.contains("Bali")&(D.LATITUDE>0)
print("Bali latitude sign errors corrected:",int(bali.sum()))
D.loc[bali,"LATITUDE"]=-D.LATITUDE[bali]
D=D[~D.SOURCE.astype(str).str.startswith("Tadashi Kimura")]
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
H["dataset"]="GCBE3"

#B. Monitoring Sites 1000
R=pd.read_excel("data/nwpacific/raw/moni1000/SAN01/results_2003-2017.xlsx")
R.columns=[str(c).replace("\n","") for c in R.columns]
S=pd.read_excel("data/nwpacific/raw/moni1000/SAN01/spots.xlsx")
S.columns=[str(c).replace("\n","") for c in S.columns]
#Coordinates in degrees / minutes / seconds; 22 spots have undisclosed seconds (非公開): minutes precision (~1.8 km);
#spots without coordinates are dropped
num=lambda c:pd.to_numeric(S[c],errors="coerce")
S["lat"]=num("北緯(度）")+num("北緯(分）")/60+num("北緯(秒）").fillna(0)/3600
S["lon"]=num("東経（度)")+num("東経(分）")/60+num("東経(秒）").fillna(0)/3600
S=S.dropna(subset=["lat","lon"])
S["depth_m"]=S["水深範囲(m）"].astype(str).str.replace("～","-").str.extract(r"([\d.]+)\D*([\d.]*)").apply(pd.to_numeric,errors="coerce").mean(1)
key=lambda d,a,b:d[a].astype(str).str.strip() + "_" + d[b].astype(str).str.strip()
S["key"]=key(S,"サイトNo.","調査地(spot)No.")
R["key"]=key(R,"サイトNo.","調査地(spot)No.")
CODES={"<1":0.5,"＜1":0.5,"<5":2.5,"1～5":3,">90":95,"<0.1(0.01)":0.05}
b=R["白化率全体（％）"].astype(str).str.strip()
v=pd.to_numeric(b,errors="coerce")
v=v.fillna(b.map(CODES))
v=v.fillna(pd.to_numeric(b.str.extract(r"^(\d+)\s*\(",expand=False),errors="coerce"))   # "0\n(20)": value before the bracket
R["pct_bleached"]=v
R["date"]=pd.to_datetime(R["調査日"],errors="coerce")
print("Monitoring Sites 1000: records",len(R),"; with %:",int(v.notna().sum()),"; with date:",int(R.date.notna().sum()),
	"; spots matched:",int(R.key.isin(S.key).sum()))
R=R[R.pct_bleached.notna()&R.date.notna()].merge(S[["key","lat","lon","depth_m"]],on="key")
km,i=cKDTree(xy(L.lat.values,L.lon.values)).query(xy(R.lat.values,R.lon.values))
R["meow_ecoregion"]=L.ECOREGION.values[i]
R["impact_region"]=R.meow_ecoregion.map(ir.impact_region)
print("Monitoring Sites 1000 by coral reef province:",R.impact_region.value_counts().to_dict())
R=R[R.impact_region=="NW_Pacific"]
M=pd.DataFrame(dict(source_id="moni1000_" + R.key + "_" + R.date.dt.strftime("%Y%m%d"),year=R.date.dt.year,month=R.date.dt.month,
	day=R.date.dt.day,lat=R.lat,lon=R.lon,depth_m=R.depth_m,country="Japan",location=R["サイト名"],site_name=R["調査地名"],
	programme="Monitoring Sites 1000",source="Ministry of the Environment Japan, Monitoring Sites 1000 coral reef survey (SAN01.zip)",
	qa_code=np.nan,pct_bleached=R.pct_bleached,meow_ecoregion=R.meow_ecoregion,gcbe3_obs_timing=np.nan,dataset="Moni1000",
	spot_key=R.key))
H=pd.concat([H,M],ignore_index=True)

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
H["xprog_copy"]=False
u=~H.in_coracle.values
H.loc[u,"xprog_copy"]=cross_programme_copies(H.lat[u],H.lon[u],H.year[u],H.month[u],H.pct_bleached[u],H.programme[u])
print("Cross-programme literal copies (double submissions) not used:",int(H.xprog_copy.sum()))
H.to_csv("data/nwpacific/nwp_harmonised.csv",index=False)
print(H[~H.in_coracle].groupby(["dataset","country","year"]).agg(n=("pct_bleached","size"),pct=("pct_bleached","mean")).round(1).to_string())
print(H[~H.in_coracle].programme.value_counts().to_string())
print("Saved data/nwp_harmonised.csv")
