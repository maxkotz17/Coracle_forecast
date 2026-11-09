import os
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

#NOAA Coral Reef Watch Global Coral Bleaching Database (Spady et al.; Global_Coral_Bleaching_Database.csv and description
#docx, provided by the user 2026-10-30; 1963-2020): Tropical Atlantic observations (coral reef province Caribbean of 63) as
#candidate additions, as hawaii_external/02 and nwpacific_external/02:
# - numeric PERCENT_BLEACHED with a survey month only (ranges such as "10-20" and categories dropped, as the binned Hawaii
#   data); observations more than MAX_KM from a forecast location dropped (nwpacific_external rule)
# - programme: SOURCE (shortened); exact duplicate rows within the database (same position, date and %) removed
# - non-survey records dropped (SURVEY_TYPE general / volunteer observation, interview with dive operator, drill sample,
#   sporadic or random observations; ~10 rows)
# - literal copies of Coracle Population surveys (same year-month, within 5 km, % within 0.5) flagged in_coracle, not used;
#   programmes that are mostly copies of Coracle surveys (> 50% of rows: Reef Check, the basis of Coracle's GCBD records)
#   are dropped entirely (their remaining rows are the same surveys with different rounding: 98% have a Coracle survey
#   within 1 km in the same month)
# - measure (user check 2026-10-30): PERCENT_BLEACHED is extent (% of coral cover or of colonies bleached, database
#   description); no intensity indices among the programmes. Pale colonies: excluded by the Florida Reef Resilience
#   Program (verified with its colony counts), included by the 2005 Caribbean contributors; constant within a programme,
#   so absorbed by the site fixed effects (sites are defined within a programme, 04)
# - Florida Reef Resilience Program: the database's site summaries (2005-2017) are replaced by site values computed from
#   the FRRP DRM colony data 2005-2024 (01_frrp_download.py; 2023 = the worst bleaching on record in Florida): % bleached =
#   (bleached + partially bleached colonies) / colonies, pale excluded (FRRP's convention in the database, verified with
#   its counts); one row per site and date; depth Enddepth taken as feet (FRRP field units; 39 ft on Broward inner reefs)
# - shared rules of ../additions_utils.py (user 2026-10-30, after review_external_additions.txt): programme-name variants
#   merged (e.g. "VI TCRMP" = US Virgin Islands TCRMP); cross-programme literal copies at the same position (double
#   submissions of one survey) flagged xprog_copy, not used. Rows without a SURVEY_TYPE (2,968) pass the non-survey
#   filter; spot checks found no aerial or anecdotal records among them
#Output: data/atl_harmonised.csv. Run locally from inside Atlantic_external/ after 01_frrp_download.py.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from additions_utils import normalise_programme,cross_programme_copies
MAX_KM=10
D=pd.read_csv("data/noaa_gcbd/Global_Coral_Bleaching_Database.csv",low_memory=False,na_values=["N/A"])
D["pb"]=pd.to_numeric(D.PERCENT_BLEACHED,errors="coerce")
for c in ["LATITUDE","LONGITUDE","DAY","MONTH","YEAR"]:
	D[c]=pd.to_numeric(D[c],errors="coerce")
L=pd.read_csv("../data/location_regions.csv")
ir=pd.read_csv("../data/impact_regions.csv").set_index("ECOREGION")
xy=lambda la,lo:np.c_[la*111.2,(lo%360)*111.2*np.cos(np.deg2rad(la))]
D=D[D.LATITUDE.notna()&D.LONGITUDE.notna()]
km,i=cKDTree(xy(L.lat.values,L.lon.values)).query(xy(D.LATITUDE.values,D.LONGITUDE.values))
D["meow_ecoregion"]=L.ECOREGION.values[i]
D["impact_region"]=D.meow_ecoregion.map(ir.impact_region)
D["loc_km"]=km
D=D[D.impact_region=="Caribbean"]
n0=len(D)
D=D[D.pb.notna()&D.pb.between(0,100)&D.MONTH.between(1,12)]
print("Tropical Atlantic rows:",n0,"; numeric % with a month:",len(D))
print("More than",MAX_KM,"km from a forecast location, dropped:",int((D.loc_km>MAX_KM).sum()))
D=D[D.loc_km<=MAX_KM]
nonsurvey=D.SURVEY_TYPE.astype(str).str.contains("general observation|interview|drill sample|local divers|sporadic|random pattern|^variety",case=False)
print("Non-survey records dropped:",int(nonsurvey.sum()))
D=D[~nonsurvey]
n1=len(D)
D=D.drop_duplicates(subset=["LATITUDE","LONGITUDE","YEAR","MONTH","DAY","pb","DEPTH"])
print("Exact duplicate rows removed:",n1-len(D))
H=pd.DataFrame(dict(source_id="noaa_" + D.RECORD_ID.astype(str),year=D.YEAR.astype(int),month=D.MONTH.astype(int),day=D.DAY,
	lat=D.LATITUDE,lon=D.LONGITUDE,depth_m=pd.to_numeric(D.DEPTH.astype(str).str.extract(r"([\d.]+)",expand=False),errors="coerce"),
	country=D.COUNTRY,location=D.LOCATION,site_name=D.SITE_NAME,programme=normalise_programme(D.SOURCE.astype(str).str.split(r"[,(]| via ").str[0].str.strip().str[:60]),
	source=D.SOURCE,survey_type=D.SURVEY_TYPE,pct_bleached=D.pb,meow_ecoregion=D.meow_ecoregion))
#FRRP DRM colony data -> site values (replacing the database's FRRP rows)
H=H[H.programme!="Florida Reef Resilience Program"]
F=pd.read_csv("data/atlantic/raw/FRRP_TRANSECT_1_2_EXPORT.csv",low_memory=False)
F["date"]=pd.to_datetime(F.Date,errors="coerce")
F["bl"]=F.Bleaching.isin(["BL","PB"])
F=F.groupby(["Batch","Site","date"]).agg(lat=("Latitude","first"),lon=("Longitude","first"),depth_m=("Enddepth","first"),
	n=("bl","size"),nb=("bl","sum"),zone=("Zone","first"),subregion=("Subregion","first")).reset_index()
F=F[F.n>=5]
km,i=cKDTree(xy(L.lat.values,L.lon.values)).query(xy(F.lat.values,F.lon.values))
F=F[km<=MAX_KM]
F=pd.DataFrame(dict(source_id="frrp_" + F.Site.astype(str) + "_" + F.date.dt.strftime("%Y%m%d"),year=F.date.dt.year,month=F.date.dt.month,
	day=F.date.dt.day,lat=F.lat,lon=F.lon,depth_m=F.depth_m*0.3048,country="United States",location=F.subregion,site_name=F.Site,
	programme="Florida Reef Resilience Program",source="FRRP DRM (coraldrm.org), transects 1-2",survey_type="Belt transect 1 x 10 m (DRM)",
	pct_bleached=100*F.nb/F.n,meow_ecoregion=L.ECOREGION.values[i[km<=MAX_KM]]))
print("FRRP DRM site-dates (>= 5 colonies, <= " + str(MAX_KM) + " km):",len(F),"; years",int(F.year.min()),"-",int(F.year.max()))
H=pd.concat([H,F],ignore_index=True)
C=pd.read_csv("../../Coracle/bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv",low_memory=False,
	usecols=["Latitude_Degrees","Longitude_Degrees","Date_Year","Date_Month","Percent_Bleached","Bleaching_Level"])
C=C[(C.Bleaching_Level=="Population")&C.Latitude_Degrees.notna()]
t=cKDTree(xy(C.Latitude_Degrees.values,C.Longitude_Degrees.values))
H["in_coracle"]=[bool(((C.Date_Year.values[p]==r.year)&(C.Date_Month.values[p]==r.month)&(np.abs(C.Percent_Bleached.values[p]-r.pct_bleached)<0.6)).any()) if p else False
	for p,r in zip(t.query_ball_point(xy(H.lat.values,H.lon.values),5),H.itertuples())]
print("Literal copies of Coracle surveys:",int(H.in_coracle.sum()))
share=H.groupby("programme").in_coracle.mean()
dup_prog=share[share>0.5].index
print("Programmes mostly in Coracle, dropped:",{p:int((H.programme==p).sum()) for p in dup_prog})
H.loc[H.programme.isin(dup_prog),"in_coracle"]=True
H["xprog_copy"]=False
u=~H.in_coracle
H.loc[u,"xprog_copy"]=cross_programme_copies(H.lat[u],H.lon[u],H.year[u],H.month[u],H.pct_bleached[u],H.programme[u])
print("Cross-programme literal copies (double submissions) not used:",int(H.xprog_copy.sum()))
H.to_csv("data/atlantic/atl_harmonised.csv",index=False)
k=H[~H.in_coracle&~H.xprog_copy]
print(k.groupby("year").size().to_dict())
print(k.programme.value_counts().head(20).to_string())
print(k.survey_type.astype(str).str[:25].value_counts().head(8).to_dict())
print("Saved data/atl_harmonised.csv")
