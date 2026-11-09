import os
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

#Additions to the v2 impact-model panel from the harmonised NW Pacific (02_harmonise_nwpacific: Monitoring Sites 1000
#2003-2017 and GCBE3 2014-2017), Tropical Atlantic (02_harmonise_atlantic: NOAA CRW Global Coral Bleaching Database + FRRP)
#and other NOAA CRW observations (05_harmonise_noaa_crw: provinces other than the Caribbean and the GBR; rows already in
#Coracle or in the other additions not used), with DHW of 06; as 07_additions_hawaii.py (user decisions 2026-10-30).
#One script for the three sources (formerly nwpacific_external/04, Atlantic_external/04, noaa_crw_external/04; identical
#rules, outputs reproduced). Literal copies of Coracle surveys (02 in_coracle)
#and cross-programme literal copies (02 xprog_copy) are not used. Observations more than MAX_KM from the nearest forecast location are dropped (temperate Japanese coral
#communities 100-300 km from any reef location of the forecast: their DHW would come from a distant cell, and no
#forecast is made there).
#Sites: single-linkage clusters of survey positions within SITE_KM, per harmonised programme (org_h of 02: the same
#agency is labelled differently in 2015 and 2019) and depth band (<= DEPTH_SPLIT m vs deeper); the survey method may
#differ within a site between years. Surveys of the same site in the same year-month are averaged to one observation
#(one survey per site-month, as the Coracle panel and the GBR additions). Sites with >= 2 site-months are kept (single
#site-months carry no information with site fixed effects).
#Post-peak surveys (Coracle models peak bleaching; additions_utils.py, user 2026-10-30 after
#review_external_additions.txt): a site-month is excluded if the maximum monthly DHW of the previous 6 months reached >= 4
#and the DHW of the survey month is below half of it (the heat the corals experienced has passed). Applied to every
#site-month (first visits too). Heat-based, never on the bleaching value. Replaces the earlier repeat-round rule (earlier
#visit within 6 months and any decline below the 3-month maximum), which dropped peak surveys after minor DHW declines
#(Florida October 2023) and missed first visits after the peak (Monitoring Sites 1000 autumn surveys).
#Sensitivity column (not used in the main specification): keep_peak_bleach, the site-month with the highest % bleached
#among site-months within 6 months of each other (outcome-based; for comparison only).
#Ecoregion (for the ecoregion x month fixed effects): MEOW ecoregion of the nearest forecast location. Realm from MEOW.
#Site_IDs from SITE_ID0 of the source (GBR 900000 / 950000, Hawaii 980000, NW Pacific 990000, Atlantic 1100000, NOAA CRW 1200000).
#Output: data/<source>/<prefix>_additions_surveys.csv (Coracle columns + DHW, source_id, programme, depth_band, method, dataset,
#n_surveys, post_peak, keep_peak_bleach, coord_id). Run locally after 06 (HPC).
#Usage: python 07_additions.py <nwpacific|atlantic|noaa_crw> [MAX_KM: sensitivity run, output ..._km<MAX_KM>.csv]

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SITE_KM=0.5
DEPTH_SPLIT=6
sys.path.insert(0,".")
from additions_utils import DHW_LAGS,peak6,post_peak
SRC=sys.argv[1]
PREFIX,SITE_ID0={"nwpacific":("nwp",990000),"atlantic":("atl",1100000),"noaa_crw":("noaa",1200000)}[SRC]
D="data/" + SRC + "/" + PREFIX
MAX_KM=float(sys.argv[2]) if len(sys.argv)>2 else 10
OUT=D + "_additions_surveys.csv" if len(sys.argv)<=2 else D + "_additions_surveys_km" + sys.argv[2] + ".csv"

H=pd.read_csv(D + "_harmonised.csv",low_memory=False).merge(pd.read_csv(D + "_obs_dhw.csv"),on="source_id")
drop=H.in_coracle.astype(bool)|H.xprog_copy.astype(bool)
if "in_additions" in H:      #NOAA CRW: literal copies of the other additions
	drop|=H.in_additions.astype(bool)
H=H[~drop]
print("Observations > " + str(MAX_KM) + " km from a forecast location dropped:",int((H.coord_km>MAX_KM).sum()))
H=H[H.coord_km<=MAX_KM].reset_index(drop=True)
H["org_h"]=H.programme.fillna("unknown")
H["date"]=pd.to_datetime(dict(year=H.year,month=H.month,day=H.day.fillna(15).clip(1,28)))
if SRC!="nwpacific":
	H["dataset"]="NOAA_CRW"
H["metric"]=H.dataset
H["method"]=H.dataset
H["island"]=H.location.astype(str)
H["depth_band"]=np.where(H.depth_m.isna(),"unknown",np.where(H.depth_m<=DEPTH_SPLIT,"shallow","deep"))
xy=lambda la,lo:np.c_[la*111.2,lo*111.2*np.cos(np.deg2rad(la))]
H["site_key"]=""
for k,g in H.groupby(["org_h","depth_band"]):
	pr=cKDTree(xy(g.lat.values,g.lon.values)).query_pairs(SITE_KM,output_type="ndarray")
	_,lab=connected_components(sp.coo_matrix((np.ones(len(pr)),(pr[:,0],pr[:,1])),shape=(len(g),len(g))),directed=False)
	H.loc[g.index,"site_key"]=k[0] + "|" + k[1] + "|" + pd.Series(lab).astype(str).values
dhw_cols=["dhw"] + ["dhw_lag" + str(k) for k in DHW_LAGS if k!=0]
A=H.groupby(["site_key","year","month"]).agg(pct_bleached=("pct_bleached","mean"),n_surveys=("source_id","size"),
	source_ids=("source_id",lambda s:";".join(s)),lat=("lat","mean"),lon=("lon","mean"),depth_m=("depth_m","mean"),
	day=("date",lambda d:pd.to_datetime(d).dt.day.min()),programme=("org_h","first"),depth_band=("depth_band","first"),
	dataset=("dataset","first"),country=("country","first"),island=("island","first"),
	coord_id=("coord_id",lambda c:c.mode().iloc[0]),**{c:(c,"mean") for c in dhw_cols}).reset_index()
print("Observations:",len(H),"; site-months:",len(A),"; with > 1 survey averaged:",int((A.n_surveys>1).sum()))

#Post-peak surveys
A["t"]=A.year*12+A.month
A=A.sort_values(["site_key","t"]).reset_index(drop=True)
A["peak6"]=peak6(A)
A["post_peak"]=post_peak(A.dhw,A.peak6)
print("Post-peak site-months excluded (DHW < half of the 6-month peak >= 4):",int(A.post_peak.sum()))
print(A[A.post_peak].groupby(["year","month","programme"]).agg(n=("dhw","size"),dhw=("dhw","mean"),bl=("pct_bleached","mean")).round(1))

#Sensitivity: outcome-based peak selection (highest % bleached among site-months within 6 months of each other)
A["event"]=(A.groupby("site_key").t.diff().fillna(99)>6).groupby(A.site_key).cumsum()
A["keep_peak_bleach"]=A.index.isin(A.groupby(["site_key","event"]).pct_bleached.idxmax())

#Sites with >= 2 site-months (main specification: after the post-peak exclusion)
main=A[~A.post_peak]
nm=main.groupby("site_key").size()
A["keep"]=~A.post_peak&A.site_key.map(nm).ge(2).fillna(False).values
keys=pd.Series(sorted(A.site_key.unique()))
A["Site_ID"]=SITE_ID0 + keys.searchsorted(A.site_key)
site_pos=A.groupby("Site_ID")[["lat","lon"]].mean()
A["site_lat"]=A.Site_ID.map(site_pos.lat)
A["site_lon"]=A.Site_ID.map(site_pos.lon)

L=pd.read_csv("../data/location_regions.csv").set_index("coord_id")
out=pd.DataFrame(dict(Site_ID=A.Site_ID,Latitude_Degrees=A.site_lat,Longitude_Degrees=A.site_lon,Date_Year=A.year,Date_Month=A.month,
	Date_Day=A.day,Percent_Bleached=A.pct_bleached,Ecoregion_Name=A.coord_id.map(L.ECOREGION).values,
	Realm_Name=A.coord_id.map(L.REALM).values,Country_Name=A.country,Source=A.dataset,Bleaching_Level="Population",
	DHW=A.dhw,source_id=A.Site_ID.astype(str) + "_" + A.year.astype(str) + A.month.astype(str).str.zfill(2),programme=A.programme,
	depth_band=A.depth_band,dataset=A.dataset,location=A.island,n_surveys=A.n_surveys,source_ids=A.source_ids,
	depth_m=A.depth_m,coord_id=A.coord_id,post_peak=A.post_peak,keep=A.keep,keep_peak_bleach=A.keep_peak_bleach))
for c in ["dhw_lag" + str(k) for k in [-6,-5,-4,-3,-2,-1,1]] + ["peak6"]:
	out[c]=A[c]
out.to_csv(OUT,index=False)
k=out[out.keep]
print("Main specification: site-months",len(k),"at",k.Site_ID.nunique(),"sites; in >= 2 years:",int((k.groupby("Site_ID").Date_Year.nunique()>=2).sum()),
	"; DHW >= 4:",int((k.DHW>=4).sum()),"; years with DHW >= 4:",sorted(k[k.DHW>=4].Date_Year.unique()))
print(k.groupby(["dataset","Date_Year"]).agg(n=("DHW","size"),dhw=("DHW","mean"),bl=("Percent_Bleached","mean")).round(1))
print("Saved " + OUT)
