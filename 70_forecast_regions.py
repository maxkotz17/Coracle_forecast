import os
import pandas as pd

#Forecast regions = coral reef provinces (user 2026-10-30): the regions grouping the forecast products and the evaluation become
#the coral reef provinces of 63 (groups of MEOW provinces; Coral Triangle in its southern and northern & eastern parts), with
#the Tropical Eastern Pacific (coral reef province No_model: DHW forecast and attribution only) as region Tropical_Eastern_Pacific;
#no "Other" region. Replaces the region column of data/location_regions.csv (and of data/pixel_map.csv where present, i.e.
#on the HPC); the previous regions (15's site-majority rule) are kept as column region_2026_10_29.
#Run locally and on the HPC (after copying data/impact_regions.csv there).

ir=pd.read_csv("data/impact_regions.csv").set_index("ECOREGION").impact_region.replace({"No_model":"Tropical_Eastern_Pacific"})
L=pd.read_csv("data/location_regions.csv")
new=L.ECOREGION.map(ir)
assert new.notna().all()
for f in ["data/location_regions.csv","data/pixel_map.csv"]:
	if not os.path.exists(f):
		continue
	T=pd.read_csv(f)
	if "region_2026_10_29" not in T:
		T["region_2026_10_29"]=T.region
	T["region"]=T.coord_id.map(L.set_index("coord_id").ECOREGION.map(ir))
	assert T.region.notna().all(),f
	T.to_csv(f,index=False)
	print(f,T.region.value_counts().to_dict())
