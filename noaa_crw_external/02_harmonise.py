import os
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

#NOAA Coral Reef Watch Global Coral Bleaching Database (Spady et al.; ../Atlantic_external/Global_Coral_Bleaching_Database.csv)
#for the coral reef provinces other than the Caribbean (Atlantic_external) and the GBR (gbr_external), user 2026-10-30. Rules as
#Atlantic_external/02 (numeric % = extent with a month, within MAX_KM of a forecast location, non-survey records and exact
#duplicates removed, literal copies of Coracle surveys removed, programmes mostly in Coracle dropped), plus:
# - literal copies (same year-month, within 5 km, % within 0.5) of the additions already prepared are removed: HCBC and
#   GCBE3 Hawaii rows (hawaii_external/data/hcbc_harmonised.csv), Monitoring Sites 1000 and GCBE3 NW Pacific rows
#   (nwpacific_external/data/nwp_harmonised.csv)
# - Tadashi Kimura (Monitoring Sites 1000) rows dropped (year error in GCBE3, used from the source in nwpacific_external)
# - Hawaii and NW Pacific rows of 2014-2017 dropped: the GCBE3 effort (joint CRW / UBC) is part of this database and its
#   rows for these areas are already used via hawaii_external and nwpacific_external (some differ in rounding or
#   coordinates and escape the literal-copy test, e.g. Caldwell 2014 NWHI, Bahr & Jokiel Kaneohe Bay)
# - shared rules of ../additions_utils.py (user 2026-10-30, after review_external_additions.txt): programme-name variants
#   merged; literal copies of ALL other sources removed (Coracle, gbr_external, hawaii_external, nwpacific_external,
#   mermaid_topup Fiji; the review found 16 Coral Sea rows of H. B. Harrison that copy gbr_external surveys);
#   cross-programme literal copies at the same position flagged xprog_copy
# - Tim McClanahan (Kenya): records with a Coracle Population survey within 0.5 km in the same year-month are the same
#   surveys aggregated differently (values a few points apart; Coracle carries McClanahan's Kenya surveys), not used
#Output: data/noaa_harmonised.csv (impact_region column). Run locally from inside noaa_crw_external/.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from additions_utils import normalise_programme,literal_copies,cross_programme_copies
MAX_KM=10
D=pd.read_csv("../Atlantic_external/Global_Coral_Bleaching_Database.csv",low_memory=False,na_values=["N/A"])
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
D=D[~D.impact_region.isin(["Caribbean","GBR","No_model"])]
D=D[D.pb.notna()&D.pb.between(0,100)&D.MONTH.between(1,12)&(D.loc_km<=MAX_KM)]
D=D[~D.SOURCE.astype(str).str.startswith("Tadashi Kimura")]
nonsurvey=D.SURVEY_TYPE.astype(str).str.contains("general observation|interview|drill sample|local divers|sporadic|random pattern|^variety|aerial",case=False)
D=D[~nonsurvey].drop_duplicates(subset=["LATITUDE","LONGITUDE","YEAR","MONTH","DAY","pb","DEPTH"])
print("Rows (numeric %, month, <= " + str(MAX_KM) + " km, survey records):",len(D))
H=pd.DataFrame(dict(source_id="noaa_" + D.RECORD_ID.astype(str),year=D.YEAR.astype(int),month=D.MONTH.astype(int),day=D.DAY,
	lat=D.LATITUDE,lon=D.LONGITUDE,depth_m=pd.to_numeric(D.DEPTH.astype(str).str.extract(r"([\d.]+)",expand=False),errors="coerce"),
	country=D.COUNTRY,location=D.LOCATION,site_name=D.SITE_NAME,programme=normalise_programme(D.SOURCE.astype(str).str.split(r"[,(]| via ").str[0].str.strip().str[:60]),
	source=D.SOURCE,survey_type=D.SURVEY_TYPE,pct_bleached=D.pb,meow_ecoregion=D.meow_ecoregion,impact_region=D.impact_region))

copies=lambda H,lat,lon,year,month,pct,km=5:literal_copies(H.lat,H.lon,H.year,H.month,H.pct_bleached,lat,lon,year,month,pct,km)

C=pd.read_csv("../../Coracle/bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv",low_memory=False,
	usecols=["Latitude_Degrees","Longitude_Degrees","Date_Year","Date_Month","Percent_Bleached","Bleaching_Level"])
C=C[(C.Bleaching_Level=="Population")&C.Latitude_Degrees.notna()]
H["in_coracle"]=copies(H,C.Latitude_Degrees,C.Longitude_Degrees,C.Date_Year,C.Date_Month,C.Percent_Bleached)
share=H.groupby("programme").in_coracle.mean()
dup_prog=share[share>0.5].index
print("Literal copies of Coracle surveys:",int(H.in_coracle.sum()),"; programmes mostly in Coracle, dropped:",{p:int((H.programme==p).sum()) for p in dup_prog if (H.programme==p).sum()>5})
H.loc[H.programme.isin(dup_prog),"in_coracle"]=True
mc=(H.programme=="Tim McClanahan").values
same=np.zeros(len(H),bool)
same[mc]=literal_copies(H.lat[mc],H.lon[mc],H.year[mc],H.month[mc],np.zeros(mc.sum()),C.Latitude_Degrees,C.Longitude_Degrees,
	C.Date_Year,C.Date_Month,np.zeros(len(C)),km=0.5)
print("McClanahan Kenya records of Coracle surveys (same site and month) not used:",int((same&~H.in_coracle).sum()))
H.loc[same,"in_coracle"]=True
A=pd.read_csv("../hawaii_external/data/hcbc_harmonised.csv")
A["d"]=pd.to_datetime(A.date)
N=pd.read_csv("../nwpacific_external/data/nwp_harmonised.csv",low_memory=False)
G=pd.read_csv("../gbr_external/data/gbr_bleaching_harmonised.csv",low_memory=False)
G["pct"]=G.percent_bleached_converted.fillna(G.percent_bleached)
G=G[G.pct.notna()&G.month.notna()]
F=pd.read_csv("../mermaid_topup/data/fiji_additions_surveys.csv")
H["in_additions"]=(copies(H,A.lat,A.lon,A.d.dt.year,A.d.dt.month,A.pct_bleached)|copies(H,N.lat,N.lon,N.year,N.month,N.pct_bleached)|
	copies(H,G.lat,G.lon,G.year,G.month,G.pct)|copies(H,F.Latitude_Degrees,F.Longitude_Degrees,F.Date_Year,F.Date_Month,F.Percent_Bleached))
print("Literal copies of the Hawaii / NW Pacific / GBR / Fiji additions:",int((H.in_additions&~H.in_coracle).sum()))
hawaii=H.meow_ecoregion.isin(["Hawaii"])|H.country.astype(str).str.contains("Hawai")|H.location.astype(str).str.contains("Hawai")
gcbe3_used=(hawaii|(H.impact_region=="NW_Pacific"))&H.year.between(2014,2017)
print("Hawaii / NW Pacific rows 2014-2017 (GCBE3 effort, already used) dropped:",int((gcbe3_used&~H.in_coracle&~H.in_additions).sum()))
H.loc[gcbe3_used,"in_additions"]=True
H["xprog_copy"]=False
u=(~H.in_coracle&~H.in_additions).values
H.loc[u,"xprog_copy"]=cross_programme_copies(H.lat[u],H.lon[u],H.year[u],H.month[u],H.pct_bleached[u],H.programme[u])
print("Cross-programme literal copies (double submissions) not used:",int(H.xprog_copy.sum()))
H.to_csv("data/noaa_harmonised.csv",index=False)
k=H[~H.in_coracle&~H.in_additions&~H.xprog_copy]
print(k.groupby("impact_region").agg(n=("year","size"),years=("year",lambda y:f"{y.min()}-{y.max()}"),programmes=("programme","nunique")).to_string())
for r,g in k.groupby("impact_region"):
	print(r,":",g.programme.value_counts().head(6).to_dict())
