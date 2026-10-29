import pandas as pd

#Impact-model regions per MEOW ecoregion (user decision 2026-10-29: impact models are fitted and applied with ONE region
#definition; forecast regions (15, pixel_map / location_regions) stay as they are for products and evaluation).
#The rule of 07 / gbr_external 06 / 53 expressed in MEOW ecoregion names, so that every survey (via its forecast
#location) and every forecast location gets its region from the same table, independent of the name variants of the
#Coracle Ecoregion_Name field (e.g. MERMAID's "Sulu Sea, Philippines", which the name lists of 07 missed):
# Caribbean: realm Tropical Atlantic (incl. Brazil and West Africa, as in 07)
# GBR, Coral Triangle (S + NE), SW Pacific: the MEOW ecoregions of these forecast regions (identical to 07's lists)
# East Africa: East African Coral Coast, Northern Monsoon Current Coast, Western and Northern Madagascar, Southeast
#   Madagascar, Bight of Sofala/Swamp Coast, Delagoa, Seychelles, Mascarene Islands (07's list)
# Red Sea: Northern and Central Red Sea, Southern Red Sea, Gulf of Aden (07's list)
# Eastern Indo-Pacific: realm Eastern Indo-Pacific; Other: the rest
#Output: data/impact_regions.csv (ECOREGION, REALM, impact_region, forecast_region). Run locally.

L=pd.read_csv("data/location_regions.csv")
T=L.groupby(["ECOREGION","REALM"]).region.first().reset_index().rename(columns={"region":"forecast_region"})
east_africa=["East African Coral Coast","Northern Monsoon Current Coast","Western and Northern Madagascar","Southeast Madagascar",
	"Bight of Sofala/Swamp Coast","Delagoa","Seychelles","Mascarene Islands"]
red_sea=["Northern and Central Red Sea","Southern Red Sea","Gulf of Aden"]
def region(r):
	if r.REALM=="Tropical Atlantic":
		return "Caribbean"
	if r.forecast_region in ["GBR","SW_Pacific"]:
		return r.forecast_region
	if r.forecast_region in ["Coral_Triangle_S","Coral_Triangle_NE"]:
		return "Coral_Triangle"
	if r.ECOREGION in east_africa:
		return "East_Africa"
	if r.ECOREGION in red_sea:
		return "Red_Sea"
	if r.REALM=="Eastern Indo-Pacific":
		return "Eastern_Indo_Pacific"
	return "Other"
T["impact_region"]=T.apply(region,axis=1)
T.to_csv("data/impact_regions.csv",index=False)
d=T[T.impact_region!=T.forecast_region.replace({"Coral_Triangle_S":"Coral_Triangle","Coral_Triangle_NE":"Coral_Triangle"})]
print("Ecoregions whose impact region differs from the forecast region:")
print(d.to_string(index=False))
print(T.impact_region.value_counts())
