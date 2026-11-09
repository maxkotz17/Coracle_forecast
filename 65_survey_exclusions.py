import pandas as pd

#Targeted survey exclusions of the new baseline (user decision 2026-10-29, option (a); reasons in data_exclusions.txt):
#Coracle Population surveys excluded from the v2 impact models (53) and the v2 validation sample (31/41/44/47/55 <spec>,
#via impact.drop_excluded). The GBR post-peak rounds (Keppel June / October 2020) are already excluded in bleaching_additions/04_select_gbr.py.
# post_peak_mortality: Tanzania (Kenya and Tanzania coast), MERMAID, July-November 2024: surveyed 2-7 months after the
#   2024 heat peak (8-13.5 DHW in the previous 6-12 months, DHW at survey ~0); MERMAID colony categories show 0-3%
#   bleached but 40-64% recently dead colonies, which Percent_Bleached counts as bleached
# protocol_no_pale: Madagascar (North and north-east / West Madagascar), MERMAID, 2016 ("2016 bleaching surveys"): no
#   pale category recorded (every later Madagascar project records 3-27% pale), 60-100 colonies per site (later 170-340),
#   and no relationship with DHW across sites (OLS slope 1.4 +- 2.2, R2 0.02; 73-88% bleached at 1.5-5.6 DHW)
#A general post-peak rule (max DHW in the previous 6 / 9 months >= 4 and DHW at survey < half of it) is a sensitivity
#test only (66_postpeak_sensitivity.R).
#Output: data/excluded_surveys.csv (Site_ID, Date_Year, Date_Month, Country_Name, Ecoregion_Name, Source,
#Percent_Bleached, DHW, reason). Run locally.

DF=pd.read_csv("../Coracle/bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv",low_memory=False)
DF=DF[DF.Bleaching_Level=="Population"]
mermaid=DF.Source=="Mermaid"
tz=mermaid&(DF.Ecoregion_Name=="Kenya and Tanzania coast")&(DF.Country_Name=="Tanzania")&(DF.Date_Year==2024)&DF.Date_Month.between(7,11)
mg=mermaid&DF.Ecoregion_Name.isin(["North and north-east Madagascar","West Madagascar"])&(DF.Date_Year==2016)
X=pd.concat([DF[tz].assign(reason="post_peak_mortality"),DF[mg].assign(reason="protocol_no_pale")])
X=X[["Site_ID","Date_Year","Date_Month","Country_Name","Ecoregion_Name","Source","Percent_Bleached","DHW","reason"]]
X["Site_ID"]=X.Site_ID.astype(float).astype(int)
X.to_csv("data/excluded_surveys.csv",index=False)
print(X.groupby("reason").agg(n=("Site_ID","size"),sites=("Site_ID","nunique"),bleached=("Percent_Bleached","mean"),dhw=("DHW","mean")).round(1))
