import pandas as pd

#Impact-model regions per MEOW ecoregion (one region definition for fitting (53) and applying (impact.py) the impact
#models; user decisions 2026-10-29 and 2026-10-30). Scheme of 2026-10-30: groups of whole MEOW provinces (Spalding et al.
#2007), merged within a realm; a group gets its own model if it has >= 40 surveys at DHW >= 4 in >= 3 years, provinces
#without enough data join a neighbouring group of the same realm (evolutionary affinity):
# Caribbean (label "Tropical Atlantic"): Tropical NW / SW Atlantic, North Brazil Shelf, Gulf of Guinea, West African
#   Transition, Lusitanian
# GBR: Northeast and East Central Australian Shelf, Lord Howe and Norfolk Islands
# Coral_Triangle: Western and Eastern Coral Triangle, Sunda Shelf, Java Transitional, Andaman, Sahul Shelf, Northwest and
#   West Central Australian Shelf (split for products and a sensitivity fit: CT_S / CT_NE below)
# Western_Indian_Ocean: Western Indian Ocean, Central Indian Ocean Islands, West and South Indian Shelf, Bay of Bengal,
#   Agulhas
# Red_Sea (label "Red Sea & Arabia"): Red Sea and Gulf of Aden, Somali/Arabian
# NW_Pacific: South China Sea, South Kuroshio, Tropical Northwestern Pacific, Warm Temperate Northwest Pacific
# SW_Pacific (label "SW Pacific & E Indo-Pacific"): Tropical Southwestern Pacific + realm Eastern Indo-Pacific (Southeast,
#   Central Polynesia, Marquesas, Hawaii, Marshall/Gilbert/Ellis; no surveys at DHW >= 4 of its own)
# No_model: Tropical East Pacific, Galapagos, Warm Temperate Northeast Pacific (own realm, 18 surveys; the GBR-dominated global
#   model is not a defensible stand-in): DHW forecast and attribution only, no bleaching
#ct_part: Coral Triangle split (as the forecast regions of 15, extended to the added ecoregions): NE = Eastern Philippines,
#Palawan/North Borneo, Northeast Sulawesi, Halmahera and the Eastern Coral Triangle province; S = the rest. Separate
#impact models for the two parts (user 2026-10-30: slopes 4.7 vs 2.3, both with enough data): impact_region
#Coral_Triangle_S / Coral_Triangle_NE (impact_group keeps the pooled Coral_Triangle).
#The previous table (scheme of 2026-10-29: 07's ecoregion lists) is kept as data/impact_regions_2026-10-29.csv.
#Output: data/impact_regions.csv (ECOREGION, PROVINCE, REALM, forecast_region, impact_region, ct_part, impact_group). Run locally.

PROVINCES={
	"Caribbean":["Tropical Northwestern Atlantic","Tropical Southwestern Atlantic","North Brazil Shelf","Gulf of Guinea",
		"West African Transition","Lusitanian"],
	"GBR":["Northeast Australian Shelf","East Central Australian Shelf","Lord Howe and Norfolk Islands"],
	"Coral_Triangle":["Western Coral Triangle","Eastern Coral Triangle","Sunda Shelf","Java Transitional","Andaman","Sahul Shelf",
		"Northwest Australian Shelf","West Central Australian Shelf"],
	"Western_Indian_Ocean":["Western Indian Ocean","Central Indian Ocean Islands","West and South Indian Shelf","Bay of Bengal","Agulhas"],
	"Red_Sea":["Red Sea and Gulf of Aden","Somali/Arabian"],
	"NW_Pacific":["South China Sea","South Kuroshio","Tropical Northwestern Pacific","Warm Temperate Northwest Pacific"],
	"SW_Pacific":["Tropical Southwestern Pacific","Southeast Polynesia","Central Polynesia","Marquesas","Hawaii",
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
T["impact_group"]=T.impact_region
T.loc[ct,"impact_region"]="Coral_Triangle_" + T.loc[ct,"ct_part"]
T.to_csv("data/impact_regions.csv",index=False)
print(T.groupby("impact_region").size())
n=L.merge(T[["ECOREGION","impact_region","ct_part"]],on="ECOREGION").groupby(["impact_region","ct_part"]).size()
print("Forecast locations:");print(n)
