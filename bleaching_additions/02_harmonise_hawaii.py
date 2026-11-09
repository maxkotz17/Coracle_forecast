import os
import sys
import numpy as np
import pandas as pd

#Harmonised HCBC observations (01) in one table, one row per observation (user decisions 2026-10-30): % of colonies
#bleached (2015 PctAffected = partially + fully bleached colonies; 2014 site means Pct_Bleached_mn) and % of coral cover
#bleached (2019 F_CoralBleached) are kept; 2019 rows with only a severity bin (F_CoralBleached_Bin, no value) are
#dropped. The 2015 rows of the PacIOOS 2014-15 layer duplicate the 2015 layer and are not used.
#org_h: organisation names harmonised across years (the same agencies are labelled differently in 2015 and 2019, e.g.
#NOAA-CREP / NOAA_ESD, TNC / TNC Hawaii, HIMB / HIMB_CREL, DLNR/DAR / DAR_*; joint surveys go to the first partner).
#The 2014 Northwestern Hawaiian Islands rows have no organisation in the layer: org NWHI_2014.
#GCBE3 Hawaii rows (Eakin et al. 2025 Supplementary Data 1, nwpacific_external/data/raw/gcbe3.csv; 2014-2017, user
#2026-10-30): numeric % only; programme from the data point of contact / source (Keisha Bahr, Paul Jokiel -> HIMB;
#Courtney Couch / NOAA PIFSC -> NOAA; Hal Koike, Lindsey Kramer / DLNR DAR -> DAR; others by their source name); not
#used: literal copies of HCBC records (same year-month, within 1 km, same %) and the 2014 Northwestern Hawaiian Islands
#site rows (Caldwell / Couch et al.), the same campaign as the HCBC 2014 site means.
#Cross-organisation (org_h) literal copies at the same position (double submissions of one survey; ../additions_utils.py, user
#2026-10-30 after review_external_additions.txt) are flagged xprog_copy and not used.
#Output: data/hcbc_harmonised.csv (source_id, layer, year, month, date, lat, lon, depth_m, island, org, org_h, dataset,
#method, metric, pct_bleached, live_cover, xprog_copy). Run locally from inside hawaii_external/ after 01.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from additions_utils import cross_programme_copies
ms=lambda s:pd.to_datetime(s,unit="ms")
a=pd.read_csv("data/hawaii/raw/hcbc_2019.csv")
print("2019:",len(a),"rows;",int(a.F_CoralBleached.isna().sum()),"without a % value dropped (bins only or empty)")
a=a[a.F_CoralBleached.notna()]
A=pd.DataFrame(dict(source_id="hcbc2019_" + a.ObjectId.astype(str),layer="HCBC_2019",date=ms(a.ObservationDate),lat=a.Latitude_DD,
	lon=a.Longitude_DD,depth_m=a.Depth_ft*0.3048,island=a.Island_Name,org=a.Organization_Name,dataset=a.Dataset_Name,
	method=a.Survey_Name,metric="pct_coral_cover",pct_bleached=a.F_CoralBleached,live_cover=a.F_LiveCoralCover))
b=pd.read_csv("data/hawaii/raw/hcbc_2015.csv")
B=pd.DataFrame(dict(source_id="hcbc2015_" + b.ObjectId.astype(str),layer="HCBC_2015",date=ms(b.ObservationDate),lat=b.Latitude_DD,
	lon=b.Longitude_DD,depth_m=b.Depth_m,island=b.Island_Name,org=b.Organization_Name,dataset=b.Dataset_Name,method=b.Method_Type,
	metric="pct_colonies",pct_bleached=b.PctAffected,live_cover=b.PercentLiveCoralCover))
c=pd.read_csv("data/hawaii/raw/hcbc_2014_15.csv")
c=c[c.Year.astype(str).str.startswith("2014")]
C=pd.DataFrame(dict(source_id="hcbc2014_" + c.ObjectId.astype(str),layer="PacIOOS_HCBC_2014_15",date=ms(c.Date),lat=c.Latitude,
	lon=c.Longitude,depth_m=c.Depth_m,island=c.Island,org="NWHI_2014",dataset=c.Dataset_Name,
	method=c.Habitat,metric="pct_colonies",pct_bleached=c.Pct_Bleached_mn,live_cover=c.PercentLiveCoralCover))
H=pd.concat([A,B,C],ignore_index=True)

#GCBE3 Hawaii rows
G=pd.read_csv("data/nwpacific/raw/gcbe3.csv",low_memory=False)
G=G[G.COUNTRY=="Hawaiian Islands (USA)"].copy()
for c in ["LATITUDE","LONGITUDE"]:
	G[c]=pd.to_numeric(G[c].astype(str).str.replace("\xa0","").str.strip(),errors="coerce")
G["pb"]=pd.to_numeric(G.PERCENT_BLEACHED,errors="coerce")
G=G[G.pb.notna()&G.LATITUDE.notna()]
who=(G.DATA_POINT_OF_CONTACT.astype(str) + " " + G.SOURCE.astype(str) + " " + G.CITATION.astype(str))
G["org"]=np.select([who.str.contains("Bahr|Jokiel|Rodgers"),who.str.contains("Couch|Pacific Islands Fisheries|Caldwell"),
	who.str.contains("Koike|Kramer|DLNR|Aquatic Resources")],["HIMB","NOAA","DAR"],"GCBE3_" + G.SOURCE.astype(str).str[:30])
nwhi14=(G.YEAR==2014)&(G.LATITUDE>23.2)
print("GCBE3 Hawaii numeric rows:",len(G),"; 2014 NWHI rows (same campaign as HCBC 2014) not used:",int(nwhi14.sum()))
G=G[~nwhi14]
G=pd.DataFrame(dict(source_id="gcbe3_" + G.DATA_ID.astype(str),layer="GCBE3",
	date=pd.to_datetime(dict(year=G.YEAR,month=G.MONTH,day=pd.to_numeric(G.DATE,errors="coerce").fillna(15).clip(1,28))),
	lat=G.LATITUDE,lon=G.LONGITUDE,depth_m=G.MAX_DEPTH,island=G.LOCATION,org=G.org,dataset=G.SOURCE.astype(str).str[:60],
	method=G.SITE_NAME.astype(str),metric="gcbe3_pct",pct_bleached=G.pb,live_cover=np.nan))
from scipy.spatial import cKDTree
xy=lambda la,lo:np.c_[la*111.2,(lo%360)*111.2*np.cos(np.deg2rad(la))]
t=cKDTree(xy(H.lat.values,H.lon.values))
copy=[bool(((H.date.iloc[p].dt.to_period("M")==r.date.to_period("M"))&((H.pct_bleached.iloc[p]-r.pct_bleached).abs()<0.6)).any())
	for p,r in zip(t.query_ball_point(xy(G.lat.values,G.lon.values),1.0),G.itertuples())]
print("GCBE3 Hawaii rows that copy HCBC records, not used:",int(np.sum(copy)))
G=G[~np.array(copy)]
H=pd.concat([H,G],ignore_index=True)
H["year"]=H.date.dt.year
H["month"]=H.date.dt.month
ORG={"NOAA-CREP":"NOAA","NOAA_ESD":"NOAA","DAR_Kona_NOAA_ESD":"DAR","TNC_NOAA_ESD":"TNC","TNC":"TNC","TNC Hawaii":"TNC","TNC_Hawaii":"TNC",
	"HIMB":"HIMB","HIMB_CREL":"HIMB","DLNR/DAR; PCSU":"DAR","DAR":"DAR","DAR_Kauai":"DAR","DAR_Kona":"DAR","DAR_Kona_Hilo":"DAR","DAR_Maui":"DAR"}
H["org_h"]=H.org.map(ORG).fillna(H.org)
#All Hawaiian reefs lie west of Greenwich at -154 to -178.4 deg: positive longitudes are sign errors (one 2014 French
#Frigate Shoals record at +166.18)
print("Longitudes with a sign error corrected:",int((H.lon>0).sum()))
H.loc[H.lon>0,"lon"]=-H.lon
H=H.dropna(subset=["lat","lon","pct_bleached","date"])
H=H[["source_id","layer","year","month","date","lat","lon","depth_m","island","org","org_h","dataset","method","metric","pct_bleached","live_cover"]].reset_index(drop=True)
H["xprog_copy"]=cross_programme_copies(H.lat,H.lon,H.year,H.month,H.pct_bleached,H.org_h)
print("Cross-organisation literal copies (double submissions) not used:",int(H.xprog_copy.sum()))
H.to_csv("data/hawaii/hcbc_harmonised.csv",index=False)
print(H.groupby(["year","metric"]).agg(n=("source_id","size"),orgs=("org_h","nunique"),pct=("pct_bleached","mean")).round(1))
print(H.groupby(["year","org","org_h"]).size().to_string())
print("Saved data/hcbc_harmonised.csv")
