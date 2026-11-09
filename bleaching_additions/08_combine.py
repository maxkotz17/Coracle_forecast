import os
import numpy as np
import pandas as pd

#All bleaching-observation additions to the Coracle panel in ONE file (user 2026-11-09), read by panel_additions.R (53, 67,
#66 and the exploratory comparisons), 26 v2 and 74. One row per candidate site-month of each source, in the order
#gbr, hawaii, nwpacific, atlantic, noaa_crw, fiji (the order in which 53 and 26 have always stacked them):
# addition   source (gbr | hawaii | nwpacific | atlantic | noaa_crw | fiji)
# dataset    label of the source in the benchmark panel of 53 (gbr_external_<survey type> for the GBR, kept from the
#            original folder so that existing outputs keep their labels; otherwise = addition)
# keep       enters the panel (post-peak rule of additions_utils.py, sites with >= 2 site-months; GBR: 06's keep);
#            readers also require a DHW
# DHW        observed CoralTemp DHW of the survey month (06), dhw_lag<k> and peak6 where available
# the Coracle columns (Site_ID, Latitude_Degrees, ..., coord_id) and each source's own columns; a source's own `dataset`
# column (NW Pacific: Moni1000 / GCBE3; NOAA: NOAA_CRW) is renamed source_dataset
#Inputs: data/gbr/coracle_additions_{surveys,dhw}.csv (04_select_gbr, 06), data/hawaii/hawaii_additions_surveys.csv
#(07_additions_hawaii), data/{nwpacific,atlantic,noaa_crw}/*_additions_surveys.csv (07_additions), data/fiji/fiji_surveys.csv +
#fiji_obs_dhw.csv (04_select_fiji, 06). Output: data/additions_surveys.csv. Run locally after 07.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
parts=[]
#GBR: surveys of 04 + DHW and keep of 06 (same rows, same order)
S=pd.read_csv("data/gbr/coracle_additions_surveys.csv")
D=pd.read_csv("data/gbr/coracle_additions_dhw.csv")
assert (S.source_id.values==D.source_id.values).all()
S["DHW"]=D.dhw.values
for c in [c for c in D.columns if c.startswith("dhw_lag")]+["peak6","post_peak","keep"]:
	S[c]=D[c].values
S["dataset"]="gbr_external_" + S.survey_type
parts.append(("gbr",S))
for k,f in [("hawaii","data/hawaii/hawaii_additions_surveys.csv"),("nwpacific","data/nwpacific/nwp_additions_surveys.csv"),
		("atlantic","data/atlantic/atl_additions_surveys.csv"),("noaa_crw","data/noaa_crw/noaa_additions_surveys.csv")]:
	A=pd.read_csv(f,low_memory=False).rename(columns={"dataset":"source_dataset"})
	A["dataset"]=k
	parts.append((k,A))
F=pd.read_csv("data/fiji/fiji_surveys.csv")
FD=pd.read_csv("data/fiji/fiji_obs_dhw.csv")
assert (F[["Site_ID","Date_Year","Date_Month"]].values==FD[["Site_ID","Date_Year","Date_Month"]].values).all()
F=pd.concat([F,FD.drop(columns=["Site_ID","Date_Year","Date_Month"])],axis=1)
F["dataset"]="fiji"
parts.append(("fiji",F))
out=[]
for k,A in parts:
	A=A.copy()
	A.insert(0,"addition",k)
	A["keep"]=A.keep.astype(str).str.lower().eq("true")
	out.append(A)
C=pd.concat(out,ignore_index=True)
first=["addition","dataset","keep","Site_ID","Latitude_Degrees","Longitude_Degrees","Date_Year","Date_Month","Date_Day","Percent_Bleached",
	"Ecoregion_Name","Realm_Name","Country_Name","Source","Bleaching_Level","DHW","coord_id"]
C=C[first + [c for c in C.columns if c not in first]]
k=C.keep&C.DHW.notna()
dup=C[k].duplicated(["Site_ID","Date_Year","Date_Month"]).sum()
assert dup==0,dup
C.to_csv("data/additions_surveys.csv",index=False)
print(pd.DataFrame(dict(candidates=C.groupby("addition",sort=False).size(),panel=C[k].groupby("addition",sort=False).size(),
	sites=C[k].groupby("addition",sort=False).Site_ID.nunique())).to_string())
print("Saved data/additions_surveys.csv:",len(C),"rows,",int(k.sum()),"in the panel")
