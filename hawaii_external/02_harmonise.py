import os
import numpy as np
import pandas as pd

#Harmonised HCBC observations (01) in one table, one row per observation (user decisions 2026-10-30): % of colonies
#bleached (2015 PctAffected = partially + fully bleached colonies; 2014 site means Pct_Bleached_mn) and % of coral cover
#bleached (2019 F_CoralBleached) are kept; 2019 rows with only a severity bin (F_CoralBleached_Bin, no value) are
#dropped. The 2015 rows of the PacIOOS 2014-15 layer duplicate the 2015 layer and are not used.
#org_h: organisation names harmonised across years (the same agencies are labelled differently in 2015 and 2019, e.g.
#NOAA-CREP / NOAA_ESD, TNC / TNC Hawaii, HIMB / HIMB_CREL, DLNR/DAR / DAR_*; joint surveys go to the first partner).
#The 2014 Northwestern Hawaiian Islands rows have no organisation in the layer: org NWHI_2014.
#Output: data/hcbc_harmonised.csv (source_id, layer, year, month, date, lat, lon, depth_m, island, org, org_h, dataset,
#method, metric, pct_bleached, live_cover). Run locally from inside hawaii_external/ after 01.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
ms=lambda s:pd.to_datetime(s,unit="ms")
a=pd.read_csv("data/raw/hcbc_2019.csv")
print("2019:",len(a),"rows;",int(a.F_CoralBleached.isna().sum()),"without a % value dropped (bins only or empty)")
a=a[a.F_CoralBleached.notna()]
A=pd.DataFrame(dict(source_id="hcbc2019_" + a.ObjectId.astype(str),layer="HCBC_2019",date=ms(a.ObservationDate),lat=a.Latitude_DD,
	lon=a.Longitude_DD,depth_m=a.Depth_ft*0.3048,island=a.Island_Name,org=a.Organization_Name,dataset=a.Dataset_Name,
	method=a.Survey_Name,metric="pct_coral_cover",pct_bleached=a.F_CoralBleached,live_cover=a.F_LiveCoralCover))
b=pd.read_csv("data/raw/hcbc_2015.csv")
B=pd.DataFrame(dict(source_id="hcbc2015_" + b.ObjectId.astype(str),layer="HCBC_2015",date=ms(b.ObservationDate),lat=b.Latitude_DD,
	lon=b.Longitude_DD,depth_m=b.Depth_m,island=b.Island_Name,org=b.Organization_Name,dataset=b.Dataset_Name,method=b.Method_Type,
	metric="pct_colonies",pct_bleached=b.PctAffected,live_cover=b.PercentLiveCoralCover))
c=pd.read_csv("data/raw/hcbc_2014_15.csv")
c=c[c.Year.astype(str).str.startswith("2014")]
C=pd.DataFrame(dict(source_id="hcbc2014_" + c.ObjectId.astype(str),layer="PacIOOS_HCBC_2014_15",date=ms(c.Date),lat=c.Latitude,
	lon=c.Longitude,depth_m=c.Depth_m,island=c.Island,org="NWHI_2014",dataset=c.Dataset_Name,
	method=c.Habitat,metric="pct_colonies",pct_bleached=c.Pct_Bleached_mn,live_cover=c.PercentLiveCoralCover))
H=pd.concat([A,B,C],ignore_index=True)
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
H=H[["source_id","layer","year","month","date","lat","lon","depth_m","island","org","org_h","dataset","method","metric","pct_bleached","live_cover"]]
H.to_csv("data/hcbc_harmonised.csv",index=False)
print(H.groupby(["year","metric"]).agg(n=("source_id","size"),orgs=("org_h","nunique"),pct=("pct_bleached","mean")).round(1))
print(H.groupby(["year","org","org_h"]).size().to_string())
print("Saved data/hcbc_harmonised.csv")
