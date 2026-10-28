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
#Sites: single-linkage clusters of survey positions within SITE_KM, per survey type; sites with >= 2 surveys are kept
#(repeat surveys in the same year included). Each survey gets Coracle's ecoregion and realm of the nearest Coracle site
#(sites with >= 2 surveys of the same type). Ecoregion: MEOW ecoregion of the nearest forecast location (coord_id),
#mapped to Coracle's (Veron-type) ecoregion names: MEOW Coral Sea -> Coral Sea; MEOW Torres Strait / Central and
#Southern GBR -> "Central and northern Great Barrier Reef" north of 20.5S, "Southern Great Barrier Reef" south of it
#(Coracle's sites split at 20.35S / 20.74S; Swains and Capricorn-Bunker reefs go to Southern GBR); Tweed-Moreton ->
#Moreton Bay. Realm: Central Indo-Pacific. The nearest forecast location's
#observed CoralTemp monthly DHW is extracted on the HPC by 05_extract_obs_dhw.py.
#Output: data/coracle_additions_surveys.csv. Run from inside gbr_external/ after 02 and 03.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SITE_KM=0.5
SITE_ID0=900000

H=pd.read_csv("data/gbr_bleaching_harmonised.csv",low_memory=False)
sub=H.sub_source.astype(str)
dup=H.possible_dup_other_source.fillna("")
in_coracle=H.likely_in_coracle.fillna(False).astype(bool)
#GCBE3 rows duplicating another new source (e.g. the AIMS Cantin in-water rows)
gcbe3_copy=(H.source=="eakin2026_gcbe3")&dup.str.contains("nesp_twq|jcu_|ecorrap|aims_keppel")
transect=((H.data_type=="transect")&~sub.str.startswith("Angus Thompson")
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
A["n_site"]=A.groupby(["survey_type","site_k"]).lat.transform("size")
A=A[A.n_site>=2].copy()
keys=A[["survey_type","site_k"]].drop_duplicates().sort_values(["survey_type","site_k"]).reset_index(drop=True)
keys["Site_ID"]=SITE_ID0 + np.arange(len(keys))
A=A.merge(keys,on=["survey_type","site_k"])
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
gbr=A.meow.isin(["Torres Strait Northern Great Barrier Reef","Central and Southern Great Barrier Reef"])
A["Ecoregion_Name"]=np.select([A.meow=="Coral Sea",gbr&(A.site_lat>-20.5),gbr,A.meow=="Tweed-Moreton"],
	["Coral Sea","Central and northern Great Barrier Reef","Southern Great Barrier Reef","Moreton Bay, eastern Australia"],"")
assert (A.Ecoregion_Name!="").all(),A.loc[A.Ecoregion_Name=="","meow"].unique()
A["Realm_Name"]="Central Indo-Pacific"

out=pd.DataFrame(dict(Site_ID=A.Site_ID,Latitude_Degrees=A.site_lat,Longitude_Degrees=A.site_lon,Date_Year=A.year,
	Date_Month=A.month,Date_Day=A.day,Percent_Bleached=A.percent_bleached,Ecoregion_Name=A.Ecoregion_Name,
	Realm_Name=A.Realm_Name,Country_Name="Australia",Source="GBR_external_" + A.survey_type,Bleaching_Level="Population",
	survey_type=A.survey_type,source=A.source,sub_source=A.sub_source,source_id=A.source_id,survey_lat=A.lat,survey_lon=A.lon,
	depth_m=A.depth_m,coord_id=A.coord_id,coord_km=A.coord_km,meow_ecoregion=A.meow))
out=out.sort_values(["survey_type","Site_ID","Date_Year","Date_Month"]).reset_index(drop=True)
out.to_csv("data/coracle_additions_surveys.csv",index=False)
print(out.groupby("survey_type").agg(surveys=("Site_ID","size"),sites=("Site_ID","nunique"),
	bleached10=("Percent_Bleached",lambda v:(v>=10).sum()),years=("Date_Year",lambda v:str(v.min()) + "-" + str(v.max()))))
print(out.groupby(["survey_type","Ecoregion_Name"]).size())
print("Max distance to forecast location (km):",round(out.coord_km.max(),2))
print("Saved data/coracle_additions_surveys.csv")
