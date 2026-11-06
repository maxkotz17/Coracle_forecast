import pandas as pd

#Impact-model regions per MEOW ecoregion (one region definition for fitting (53) and applying (impact.py) the impact
#models; user decisions 2026-10-29 and 2026-10-30). Scheme of 2026-10-30: groups of whole MEOW provinces (Spalding et al.
#2007), merged within a realm; a group gets its own model if it has >= 40 surveys at DHW >= 4 in >= 3 years, provinces
#without enough data join a neighbouring group of the same realm (evolutionary affinity):
# Caribbean (label "Tropical Atlantic"): Tropical NW / SW Atlantic, North Brazil Shelf, Gulf of Guinea, West African
#   Transition, Lusitanian
# GBR: Northeast and East Central Australian Shelf, Lord Howe and Norfolk Islands
# Coral_Triangle: Western and Eastern Coral Triangle, Sunda Shelf, Java Transitional, Andaman, Sahul Shelf, Northwest and
#   West Central Australian Shelf (one coral reef province since 2026-11-06; ct_part below only for a sensitivity fit, 67)
# Western_Indian_Ocean: Western Indian Ocean, Central Indian Ocean Islands, West and South Indian Shelf, Bay of Bengal,
#   Agulhas
# Red_Sea (label "Red Sea & Arabia"): Red Sea and Gulf of Aden, Somali/Arabian
# NW_Pacific: South China Sea, South Kuroshio, Tropical Northwestern Pacific, Warm Temperate Northwest Pacific
# Central_Pacific (label "Central Pacific"; "SW Pacific & E Indo-Pacific" until 2026-11-06): Tropical Southwestern Pacific + realm Eastern Indo-Pacific (Southeast,
#   Central Polynesia, Marquesas, Hawaii, Marshall/Gilbert/Ellis; no surveys at DHW >= 4 of its own)
# No_model: Tropical East Pacific, Galapagos, Warm Temperate Northeast Pacific (own realm, 18 surveys; the GBR-dominated global
#   model is not a defensible stand-in): DHW forecast and attribution only, no bleaching
#User 2026-11-06 (after discussion with colleagues; aggregation should follow MEOW): the two Coral Triangle parts (separate since
#2026-10-30) rejoined into one coral reef province, SW Pacific & E Indo-Pacific renamed Central Pacific (same MEOW provinces).
#ct_part: only for the sensitivity fit of the former split in 67 (NE = Eastern Philippines, Palawan/North Borneo, Northeast
#Sulawesi, Halmahera and the Eastern Coral Triangle province; S = the rest).
#Previous tables: data/impact_regions_2026-10-29.csv (07's ecoregion lists), data/impact_regions_2026-11-05.csv (split Coral Triangle).
#Output: data/impact_regions.csv (ECOREGION, PROVINCE, REALM, forecast_region, impact_region, ct_part). Run locally.

PROVINCES={
	"Caribbean":["Tropical Northwestern Atlantic","Tropical Southwestern Atlantic","North Brazil Shelf","Gulf of Guinea",
		"West African Transition","Lusitanian"],
	"GBR":["Northeast Australian Shelf","East Central Australian Shelf","Lord Howe and Norfolk Islands"],
	"Coral_Triangle":["Western Coral Triangle","Eastern Coral Triangle","Sunda Shelf","Java Transitional","Andaman","Sahul Shelf",
		"Northwest Australian Shelf","West Central Australian Shelf"],
	"Western_Indian_Ocean":["Western Indian Ocean","Central Indian Ocean Islands","West and South Indian Shelf","Bay of Bengal","Agulhas"],
	"Red_Sea":["Red Sea and Gulf of Aden","Somali/Arabian"],
	"NW_Pacific":["South China Sea","South Kuroshio","Tropical Northwestern Pacific","Warm Temperate Northwest Pacific"],
	"Central_Pacific":["Tropical Southwestern Pacific","Southeast Polynesia","Central Polynesia","Marquesas","Hawaii",
		"Marshall, Gilbert and Ellis Islands"],
	"No_model":["Tropical East Pacific","Galapagos","Warm Temperate Northeast Pacific"]}
CT_NE=["Eastern Philippines","Palawan/North Borneo","Northeast Sulawesi","Halmahera"]

L=pd.read_csv("data/location_regions.csv")
T=L.groupby(["ECOREGION","PROVINCE","REALM"]).region.first().reset_index().rename(columns={"region":"forecast_region"})
of={p:g for g,ps in PROVINCES.items() for p in ps}
T["impact_region"]=T.PROVINCE.map(of)
missing=T[T.impact_region.isna()]
assert missing.empty,"Provinces without a group: " + ", ".join(missing.PROVINCE.unique())
ct=T.impact_region=="Coral_Triangle"
T["ct_part"]=""
T.loc[ct,"ct_part"]="S"
T.loc[ct&(T.ECOREGION.isin(CT_NE)|(T.PROVINCE=="Eastern Coral Triangle")),"ct_part"]="NE"
T.to_csv("data/impact_regions.csv",index=False)
print(T.groupby("impact_region").size())
n=L.merge(T[["ECOREGION","impact_region"]],on="ECOREGION").groupby("impact_region").size()
print("Forecast locations:");print(n)
