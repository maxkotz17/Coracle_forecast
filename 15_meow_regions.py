import numpy as np
import pandas as pd
import geopandas as gpd
import sys

#Regions for all forecast locations from MEOW ecoregions (Spalding et al. 2007; data/MEOW/).
#The bleaching data use different (Veron) coral ecoregions, so each MEOW ecoregion is assigned the
#majority region of the Coracle sites it contains (07_regional_impact_models.R regions); MEOW
#ecoregions without sites are "Other". Point-in-polygon join (a projected nearest join breaks for
#polygons crossing the antimeridian); nearest polygon only for unmatched points.
#Run locally. Usage: python 15_meow_regions.py <forecast locations csv: coord_id,lon,lat>

meow=gpd.read_file("data/MEOW/meow_ecos.shp").to_crs(4326)[["ECOREGION","PROVINCE","REALM","geometry"]]

def join_meow(df,lon,lat):
	g=gpd.GeoDataFrame(df,geometry=gpd.points_from_xy(df[lon],df[lat]),crs="EPSG:4326")
	j=gpd.sjoin(g,meow,how="left",predicate="within")
	j=j[~j.index.duplicated()]
	miss=j.ECOREGION.isna()
	if miss.any():
		near=gpd.sjoin_nearest(g[miss.values].to_crs(3857),meow.to_crs(3857),how="left")
		near=near[~near.index.duplicated()]
		for c in ["ECOREGION","PROVINCE","REALM"]:
			j.loc[miss,c]=near[c].values
	print(str(miss.sum()) + " points matched to nearest ecoregion")
	return pd.DataFrame(j.drop(columns=["geometry","index_right"]))

#MEOW ecoregion -> region by majority of sites
sites=pd.read_csv("data/sites_map.csv")
sites=join_meow(sites[sites.use],"coord_lon","coord_lat")
tab=sites.groupby(["ECOREGION","region"]).size().unstack(fill_value=0)
region_map=pd.DataFrame({"region":tab.idxmax(axis=1),"share":tab.max(axis=1)/tab.sum(axis=1),"nsites":tab.sum(axis=1)})
region_map.to_csv("data/meow_region_map.csv")
sites["region_meow"]=sites.ECOREGION.map(region_map.region)
print("Sites with the same region from MEOW: " + str((sites.region_meow==sites.region).sum()) + " of " + str(len(sites)))

#All forecast locations
locs=join_meow(pd.read_csv(sys.argv[1]),"lon","lat")
locs["region"]=locs.ECOREGION.map(region_map.region).fillna("Other")
locs.to_csv("data/location_regions.csv",index=False)
print(locs.region.value_counts())
