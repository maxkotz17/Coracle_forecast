import os
import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),".."))
from additions_utils import DHW_LAGS,peak6,post_peak

#HCBC observations (02, DHW of 03) as additions to the v2 impact-model panel, following gbr_external/04 (user decisions
#2026-10-30):
#Sites: single-linkage clusters of survey positions within SITE_KM, per harmonised programme (org_h of 02: the same
#agency is labelled differently in 2015 and 2019) and depth band (<= DEPTH_SPLIT m vs deeper); the survey method may
#differ within a site between years. Surveys of the same site in the same year-month are averaged to one observation
#(one survey per site-month, as the Coracle panel and gbr_external). Sites with >= 2 site-months are kept (single
#site-months carry no information with site fixed effects).
#Post-peak surveys (Coracle models peak bleaching; ../additions_utils.py, user 2026-10-30 after
#review_external_additions.txt): a site-month is excluded if the maximum monthly DHW of the previous 6 months reached >= 4
#and the DHW of the survey month is below half of it (the heat the corals experienced has passed). Applied to every
#site-month (first visits too). Heat-based, never on the bleaching value. Replaces the earlier repeat-round rule (earlier
#visit within 6 months and any decline below the 3-month maximum), which dropped peak surveys after minor DHW declines
#(Florida October 2023) and missed first visits after the peak (Monitoring Sites 1000 autumn surveys).
#Documented post-peak repeat rounds (data_exclusions.txt 2.4): the ASU December 2019 rounds on Hawaii Island (fixed
#transects revisited Aug-Dec 2019; DHW 6.8 vs a prior peak of 10.4, so not flagged by the half rule), excluded as a
#targeted exclusion (post_peak_documented; December rounds after a DHW decline, not the two December surveys without heat).
#Sensitivity columns (not used in the main specification):
# keep_peak_bleach: only the site-month with the highest % bleached among site-months within 6 months of each other
#   (outcome-based peak selection; biased upward by measurement noise, for comparison only)
# gcbd_site: Coracle (GCBD 2003-2010) Hawaii Site_ID within GCBD_KM of the HCBC site position, to link the sites
#Ecoregion (Coracle names, for the ecoregion x month fixed effects): "Eastern Hawaii" (main islands, as Coracle);
#"Northwestern Hawaiian Islands" (2014 and NOAA 2019 NWHI surveys; not in Coracle). Realm Eastern Indo-Pacific.
#Site_IDs from SITE_ID0 (above the gbr_external ranges 900000 / 950000).
#Output: data/hawaii_additions_surveys.csv (Coracle columns + DHW, source_id, programme, depth_band, method, metric,
#n_surveys, post_peak, keep_peak_bleach, gcbd_site, coord_id). Run locally from inside hawaii_external/ after 02 and 03.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SITE_KM=0.5
DEPTH_SPLIT=6
GCBD_KM=0.25
SITE_ID0=980000

H=pd.read_csv("data/hawaii/hcbc_harmonised.csv").merge(pd.read_csv("data/hawaii/hcbc_obs_dhw.csv"),on="source_id")
H=H[~H.xprog_copy.astype(bool)].reset_index(drop=True)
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
	method=("method",lambda s:"|".join(sorted(set(s.astype(str))))[:200]),metric=("metric","first"),island=("island","first"),
	coord_id=("coord_id",lambda c:c.mode().iloc[0]),**{c:(c,"mean") for c in dhw_cols}).reset_index()
print("Observations:",len(H),"; site-months:",len(A),"; with > 1 survey averaged:",int((A.n_surveys>1).sum()))

#Post-peak surveys
A["t"]=A.year*12+A.month
A=A.sort_values(["site_key","t"]).reset_index(drop=True)
A["peak6"]=peak6(A)
A["post_peak"]=post_peak(A.dhw,A.peak6)
A["post_peak_documented"]=(A.programme=="ASU")&(A.year==2019)&(A.month==12)&(A.dhw<A.peak6)
print("Post-peak site-months excluded (DHW < half of the 6-month peak >= 4):",int(A.post_peak.sum()),
	"; documented ASU December 2019 rounds:",int((A.post_peak_documented&~A.post_peak).sum()))
A["post_peak"]=A.post_peak|A.post_peak_documented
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

#Sensitivity: link to Coracle GCBD Hawaii sites within GCBD_KM
DF=pd.read_csv("../../Coracle/bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv",low_memory=False,
	usecols=["Site_ID","Latitude_Degrees","Longitude_Degrees","Ecoregion_Name","Bleaching_Level"])
G=DF[(DF.Ecoregion_Name=="Eastern Hawaii")&(DF.Bleaching_Level=="Population")].groupby("Site_ID")[["Latitude_Degrees","Longitude_Degrees"]].first()
d,i=cKDTree(xy(G.Latitude_Degrees.values,G.Longitude_Degrees.values)).query(xy(A.site_lat.values,A.site_lon.values))
A["gcbd_site"]=np.where(d<=GCBD_KM,G.index.values[i],np.nan)
A["gcbd_km"]=d
print("HCBC sites within",GCBD_KM,"km of a GCBD site:",A[A.gcbd_site.notna()].Site_ID.nunique(),"(GCBD sites:",A.gcbd_site.dropna().nunique(),")")

nwhi=A.lat>23.2
out=pd.DataFrame(dict(Site_ID=A.Site_ID,Latitude_Degrees=A.site_lat,Longitude_Degrees=A.site_lon,Date_Year=A.year,Date_Month=A.month,
	Date_Day=A.day,Percent_Bleached=A.pct_bleached,Ecoregion_Name=np.where(nwhi,"Northwestern Hawaiian Islands","Eastern Hawaii"),
	Realm_Name="Eastern Indo-Pacific",Country_Name="United States",Source="HCBC",Bleaching_Level="Population",
	DHW=A.dhw,source_id=A.Site_ID.astype(str) + "_" + A.year.astype(str) + A.month.astype(str).str.zfill(2),programme=A.programme,
	depth_band=A.depth_band,method=A.method,metric=A.metric,island=A.island,n_surveys=A.n_surveys,source_ids=A.source_ids,
	depth_m=A.depth_m,coord_id=A.coord_id,post_peak=A.post_peak,keep=A.keep,keep_peak_bleach=A.keep_peak_bleach,
	gcbd_site=A.gcbd_site,gcbd_km=A.gcbd_km))
for c in ["dhw_lag" + str(k) for k in [-6,-5,-4,-3,-2,-1,1]] + ["peak6"]:
	out[c]=A[c]
out.to_csv("data/hawaii/hawaii_additions_surveys.csv",index=False)
k=out[out.keep]
print("Main specification: site-months",len(k),"at",k.Site_ID.nunique(),"sites; in >= 2 years:",int((k.groupby("Site_ID").Date_Year.nunique()>=2).sum()),
	"; DHW >= 4:",int((k.DHW>=4).sum()),"; years with DHW >= 4:",sorted(k[k.DHW>=4].Date_Year.unique()))
print(k.groupby(["Date_Year","metric"]).agg(n=("DHW","size"),dhw=("DHW","mean"),bl=("Percent_Bleached","mean")).round(1))
print("Saved data/hawaii_additions_surveys.csv")
