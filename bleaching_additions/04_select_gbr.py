import os
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster,linkage

#New GBR surveys that can be added to the Coracle impact-model panel: in-water surveys at sites with repeat surveys
#of the SAME type (a site FE absorbs single surveys). Two survey types are kept separate:
# transect: in-water transect / quadrat / plot data giving % of colonies or of coral points bleached (measured %, not
#           categories converted to %). Excluded: GCBE3 rows contributed by A. Thompson (AIMS photo-transects; bleached
#           coral as % of all benthic points, not % of coral), AIMS in-water rows whose class %s do not sum to 100
#           (renormalised in 02), GCBE3 copies of other new sources, and rows already in Coracle
# rhis:     GBRMPA Reef Health and Impact Surveys (Eye on the Reef RHIS site means, observer's total % of living coral
#           bleached; GBRMPA 2016 campaign sites not already in Eye on the Reef). Other GCBE3 in-situ rows of
#           unspecified method are not used
# Both: documented post-peak follow-up surveys (post_peak, Keppel June / October 2020) are excluded (Coracle models
#           peak bleaching), and % bleached is % of LIVE colonies / coral where counts are given (02)
#Overlap policy (decided with the user): only literal copies of Coracle records are excluded (likely_in_coracle: same
#year-month, within 5 km, identical %). Other surveys near Coracle sites (17.5% of additions within 5 km of a Coracle
#site with a same-year survey), and surveys of the same reef-month by another programme (e.g. AIMS transect and Eye on
#the Reef RHIS, which fall in different same-type sites), are genuinely separate observations and kept; spatial
#dependence is handled by the standard errors (Conley / clustering in 06), not by exclusion.
#Sites: single-linkage clusters of survey positions within SITE_KM, per survey type, split by programme (RHIS: Eye on
#the Reef and the GBRMPA 2016 campaign count as one programme; transect sources separately) and depth band (<= DEPTH_SPLIT
#m vs deeper), so that a site is a fixed spot, depth zone and method that is resurveyed (one rule for both types; without
#the split, deeper transects in hotter months correlated 0.34 with DHW within sites). Surveys of the same site in the
#same year-month (separate spots, habitats or depths, often on the same day; they share DHW and all fixed effects) are
#averaged to one observation, as in the Coracle panel (one survey per site-month); sites with >= 2 site-months are kept
#(repeat site-months in the same year included). Ecoregion: MEOW ecoregion of the nearest forecast location (coord_id),
#mapped to Coracle's (Veron-type) ecoregion names: MEOW Coral Sea -> Coral Sea; MEOW Torres Strait / Central and
#Southern GBR -> "Central and northern Great Barrier Reef" north of 20.5S, "Southern Great Barrier Reef" south of it
#(Coracle's sites split at 20.35S / 20.74S; Swains and Capricorn-Bunker reefs go to Southern GBR); Tweed-Moreton ->
#Moreton Bay. Realm: Central Indo-Pacific. The nearest forecast location's
#observed CoralTemp monthly DHW is extracted on the HPC by 05_extract_obs_dhw.py.
#Output: data/coracle_additions_surveys.csv. Run from inside gbr_external/ after 02 and 03.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SITE_KM=0.5
AERIAL_SITE_ID0=950000
#2020 aerial scores (Hughes et al. 2021 Mendeley data, bleach_2020.csv): classes 0-5 although the paper describes 0-4.
#The 2020 survey (AIMS/GBRMPA/JCU) uses the AIMS 6-class scale (AIMS SOP 11; Cantin et al. 2024 report: 0 none, 1 1-10%,
#2 11-30%, 3 31-60%, 4 61-90%, 5 >90%); bin.score (severe = classes 3-5) splits at the same class as in other years.
#Mapped to the range mid-points 0 / 5.5 / 20.5 / 45.5 / 75.5 / 95 (user decision 2026-10-29; before: 4 and 5 both 80.5)
INCLUDE_AERIAL_2020=True
AERIAL_2020_MID={0:0.0,1:5.5,2:20.5,3:45.5,4:75.5,5:95.0}
DEPTH_SPLIT=6
SITE_ID0=900000

H=pd.read_csv("data/gbr/gbr_bleaching_harmonised.csv",low_memory=False)
sub=H.sub_source.astype(str)
dup=H.possible_dup_other_source.fillna("")
in_coracle=H.likely_in_coracle.fillna(False).astype(bool)
#GCBE3 rows duplicating another new source (e.g. the AIMS Cantin in-water rows)
gcbe3_copy=(H.source=="eakin2026_gcbe3")&dup.str.contains("nesp_twq|jcu_|ecorrap|aims_keppel")
post_peak=H.post_peak.fillna(False).astype(bool)
transect=((H.data_type=="transect")&~sub.str.startswith("Angus Thompson")&~post_peak
	&~H.percent_bleached_definition.astype(str).str.contains("renormalised")&~gcbe3_copy&~in_coracle&H.percent_bleached.notna())

#GBRMPA 2016 campaign sites that are also in Eye on the Reef (same day, within 500 m): keep the Eye on the Reef row
def km(lat1,lon1,lat2,lon2):
	return np.hypot((lat1-lat2)*111.2,(lon1-lon2)*111.2*np.cos(np.deg2rad(lat1)))
g=H[sub=="GBRMPA2016_inwater"].reset_index()
e=H[(sub=="EoR2016_inwater")&(H.data_type=="other")]
m=g.merge(e,on=["year","month","day"],suffixes=("","_e"))
gbrmpa_dup=H.index.isin(m.loc[km(m.lat,m.lon,m.lat_e,m.lon_e)<0.5,"index"])
rhis=(sub.str.startswith("EoR201")|(sub=="GBRMPA2016_inwater"))&(H.data_type=="other")&~gbrmpa_dup&~in_coracle&H.percent_bleached.notna()

A=pd.concat([H[transect].assign(survey_type="transect"),H[rhis].assign(survey_type="rhis")],ignore_index=True)
A=A.dropna(subset=["lat","lon","year","month"])
print("Candidate surveys:",A.survey_type.value_counts().to_dict())

#Same-type sites
def clusters(d):
	if len(d)==1:
		return pd.Series(1,index=d.index)
	xy=np.c_[d.lat*111.2,d.lon*111.2*np.cos(np.deg2rad(d.lat))]
	return pd.Series(fcluster(linkage(xy,"single"),SITE_KM,"distance"),index=d.index)
A["site_k"]=A.groupby("survey_type",group_keys=False)[["lat","lon"]].apply(clusters)
A["sub_source"]=A.sub_source.fillna("").astype(str)
A["programme"]=np.where(A.survey_type=="rhis","RHIS",A.sub_source.str.replace(r"AIMS20\d\d_inwater","AIMS in-water",regex=True))
A["depth_band"]=np.select([A.depth_m.isna(),A.depth_m>DEPTH_SPLIT],["unknown","deep"],"shallow")
#Average surveys of the same site and year-month
G=A.groupby(["survey_type","site_k","programme","depth_band","year","month"])
A=G.agg(day=("day","min"),percent_bleached=("percent_bleached","mean"),lat=("lat","mean"),lon=("lon","mean"),
	depth_m=("depth_m","mean"),n_surveys=("percent_bleached","size"),source=("source",lambda v:"; ".join(sorted(set(v)))),
	sub_source=("sub_source",lambda v:"; ".join(sorted(set(v)))),source_ids=("source_id",lambda v:";".join(v))).reset_index()
print("Site-months:",len(A),"; with > 1 survey averaged:",int((A.n_surveys>1).sum()))
SK=["survey_type","site_k","programme","depth_band"]
A["n_site"]=A.groupby(SK).lat.transform("size")
A=A[A.n_site>=2].copy()
keys=A[SK].drop_duplicates().sort_values(SK).reset_index(drop=True)
keys["Site_ID"]=SITE_ID0 + np.arange(len(keys))
A=A.merge(keys,on=SK)
A["source_id"]=A.Site_ID.astype(str) + "_" + A.year.astype(int).astype(str) + A.month.astype(int).astype(str).str.zfill(2)

#Aerial reef scores (third survey type): category converted to % with the Eakin et al. 2026 mid-points (02). Treated as
#independent observations (only literal copies of Coracle records would be dropped; there are none). Site = GBRMPA reef
#ID (normalised: AIMS "S" suffix removed, reef-part letters lower case), even where positions differ between years;
#one observation per reef and year-month, reefs with >= 2 site-months; own Site_IDs from AERIAL_SITE_ID0. 1998 scores
#without a month (survey window 9 Mar - 10 Apr 1998) are assigned March.
ae=H[(H.data_type=="aerial")&H.site_id_source.notna()&~in_coracle].copy()
ae["percent_bleached"]=ae.percent_bleached_converted
if INCLUDE_AERIAL_2020:
	sc=ae.bleaching_measure_original.astype(str).str.extract(r"score (\d)")[0].astype(float)
	m20=ae.year==2020
	ae.loc[m20,"percent_bleached"]=sc[m20].map(AERIAL_2020_MID)
ae=ae[ae.percent_bleached.notna()]
ae.loc[ae.month.isna()&(ae.year==1998),"month"]=3
ae["site_k"]=ae.site_id_source.astype(str).str.replace(r"S$","",regex=True).str.lower()
ae["sub_source"]=ae.sub_source.fillna("").astype(str)
G=ae.groupby(["site_k","year","month"])
ae=G.agg(day=("day","min"),percent_bleached=("percent_bleached","mean"),lat=("lat","mean"),lon=("lon","mean"),
	depth_m=("depth_m","mean"),n_surveys=("percent_bleached","size"),source=("source",lambda v:"; ".join(sorted(set(v)))),
	sub_source=("sub_source",lambda v:"; ".join(sorted(set(v)))),source_ids=("source_id",lambda v:";".join(v))).reset_index()
ae["n_site"]=ae.groupby("site_k").lat.transform("size")
ae=ae[ae.n_site>=2].copy()
rk=np.sort(ae.site_k.unique())
ae["Site_ID"]=AERIAL_SITE_ID0 + np.searchsorted(rk,ae.site_k)
ae=ae.assign(survey_type="aerial",programme="aerial",depth_band="none")
ae["source_id"]=ae.Site_ID.astype(str) + "_" + ae.year.astype(int).astype(str) + ae.month.astype(int).astype(str).str.zfill(2)
print("Aerial site-months:",len(ae),"at",ae.Site_ID.nunique(),"reefs; years",sorted(ae.year.unique()))
A=pd.concat([A,ae],ignore_index=True)
site_pos=A.groupby("Site_ID")[["lat","lon"]].mean()
A["site_lat"]=A.Site_ID.map(site_pos.lat)
A["site_lon"]=A.Site_ID.map(site_pos.lon)

#Nearest forecast location (coord_id) and its MEOW ecoregion, mapped to Coracle's ecoregion names
def km_matrix(lat,lon,rlat,rlon):
	return np.hypot((lat[:,None]-rlat[None,:])*111.2,(lon[:,None]-rlon[None,:])*111.2*np.cos(np.deg2rad(lat[:,None])))
L=pd.read_csv("../data/location_regions.csv")
L=L[L.lat.between(-30,-5)&L.lon.between(138,160)]
d=km_matrix(A.site_lat.values,A.site_lon.values,L.lat.values,L.lon.values)
A["coord_id"]=L.coord_id.values[d.argmin(1)]
A["coord_km"]=d.min(1)
A["meow"]=L.ECOREGION.values[d.argmin(1)]
#Far-northern (Torres Strait) aerial reefs whose nearest forecast location falls in an adjacent MEOW ecoregion are
#treated as Torres Strait (Central and northern GBR)
torres_adj=["Arnhem Coast to Gulf of Carpenteria","Gulf of Papua","Arafura Sea"]
print("Sites with nearest location in a Torres Strait-adjacent MEOW ecoregion:",A[A.meow.isin(torres_adj)].Site_ID.nunique())
gbr=A.meow.isin(["Torres Strait Northern Great Barrier Reef","Central and Southern Great Barrier Reef"]+torres_adj)
A["Ecoregion_Name"]=np.select([A.meow=="Coral Sea",gbr&(A.site_lat>-20.5),gbr,A.meow=="Tweed-Moreton"],
	["Coral Sea","Central and northern Great Barrier Reef","Southern Great Barrier Reef","Moreton Bay, eastern Australia"],"")
assert (A.Ecoregion_Name!="").all(),A.loc[A.Ecoregion_Name=="","meow"].unique()
A["Realm_Name"]="Central Indo-Pacific"

out=pd.DataFrame(dict(Site_ID=A.Site_ID,Latitude_Degrees=A.site_lat,Longitude_Degrees=A.site_lon,Date_Year=A.year,
	Date_Month=A.month,Date_Day=A.day,Percent_Bleached=A.percent_bleached,Ecoregion_Name=A.Ecoregion_Name,
	Realm_Name=A.Realm_Name,Country_Name="Australia",Source="GBR_" + A.survey_type.map({"transect":"transect","rhis":"RHIS","aerial":"aerial"}),Bleaching_Level="Population",
	survey_type=A.survey_type,programme=A.programme,depth_band=A.depth_band,source=A.source,sub_source=A.sub_source,source_id=A.source_id,n_surveys=A.n_surveys,
	source_ids=A.source_ids,survey_lat=A.lat,survey_lon=A.lon,
	depth_m=A.depth_m,coord_id=A.coord_id,coord_km=A.coord_km,meow_ecoregion=A.meow))
out=out.sort_values(["survey_type","Site_ID","Date_Year","Date_Month"]).reset_index(drop=True)
out.to_csv("data/gbr/coracle_additions_surveys.csv",index=False)
print(out.groupby("survey_type").agg(site_months=("Site_ID","size"),surveys=("n_surveys","sum"),sites=("Site_ID","nunique"),
	bleached10=("Percent_Bleached",lambda v:(v>=10).sum()),years=("Date_Year",lambda v:str(v.min()) + "-" + str(v.max()))))
print(out.groupby(["survey_type","Ecoregion_Name"]).size())
print("Max distance to forecast location (km):",round(out.coord_km.max(),2))
print("Saved data/coracle_additions_surveys.csv")
