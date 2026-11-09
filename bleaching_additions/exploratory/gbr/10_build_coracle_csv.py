import os
import numpy as np
import pandas as pd

#Coracle bleaching data (Final_Combined_Data_all_levels_01July2026_extravars.csv, 10,897 Population-level surveys) plus
#the new GBR surveys of 04/05 in the same format: core columns and DHW filled (observed CoralTemp monthly maximum DHW
#in the survey month at the nearest forecast location, 05; as the panel's dhw), all other extra variables left empty.
#New rows: Bleaching_Level "Population", Source "GBR_transect" / "GBR_RHIS" / "GBR_aerial", own Site_IDs (900000+
#transect/RHIS sites, 950000+ aerial reefs), one row per site-month (04).
#Outputs (data/): Coracle_extravars_plus_GBR_transect_RHIS.csv (the data of figs/impact_curves_regional_plus_transect_rhis
#.png) and Coracle_extravars_plus_GBR_transect_RHIS_aerial.csv. Run from inside bleaching_additions/exploratory/gbr/ after 04 and 05.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
CORACLE="/home/mkotz/Documents/projects/Coracle/bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv"
assert os.path.exists(CORACLE),"Coracle data not found: " + CORACLE
C=pd.read_csv(CORACLE,low_memory=False)
S=pd.read_csv("../../data/gbr/coracle_additions_surveys.csv").merge(pd.read_csv("../../data/gbr/coracle_additions_dhw.csv")[["source_id","dhw"]],on="source_id",how="left")
assert S.dhw.notna().all()
N=pd.DataFrame(index=S.index,columns=C.columns)
for c in ["Site_ID","Latitude_Degrees","Longitude_Degrees","Date_Year","Date_Month","Date_Day","Percent_Bleached","Ecoregion_Name",
	"Country_Name","Source","Realm_Name","Bleaching_Level"]:
	N[c]=S[c]
N["Ocean_Name"]="Pacific"
N["Depth_m"]=S.depth_m
N["DHW"]=S.dhw
N["survey_type"]=S.survey_type
for name,types in [("Coracle_extravars_plus_GBR_transect_RHIS",["transect","rhis"]),("Coracle_extravars_plus_GBR_transect_RHIS_aerial",["transect","rhis","aerial"])]:
	out=pd.concat([C,N[N.survey_type.isin(types)].drop(columns="survey_type")],ignore_index=True)
	out.to_csv("data/" + name + ".csv",index=False)
	print(name,len(out),"rows;",out.Source.value_counts().to_dict())
