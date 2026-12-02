import os
import numpy as np
import pandas as pd
import geopandas as gpd
from shapely.geometry import box

#Plan Stage 1b: spatial footprint of the aerial observations (04, survey_type aerial; one score per reef). Each aerial
#reef (site_id_source normalised as in 04: AIMS "S" suffix removed, lower case) is matched to the GBRMPA / Torres
#Strait reef outlines (GBR Features + TS Features, NESP TWQ 5.7 base layers, LABEL_ID; Reef polygons, else any
#feature with that ID). Per reef: outline area and maximum dimension (longest side of the minimum rotated rectangle,
#Australian Albers EPSG:3577), distance of the survey position to the outline, and the CoralTemp 0.05 deg cells the
#outline intersects. Intersected cells are mapped to forecast locations (data/forecast_locations.csv, one per cell)
#for the DHW spread across each reef (14, HPC).
#Outputs: data/aerial_footprint.csv (one row per aerial Site_ID), data/aerial_footprint_cells.csv (Site_ID, cell,
#coord_id). Run from inside bleaching_additions/exploratory/gbr/ after 04.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
G=gpd.read_file("../../data/gbr/raw/nesp_twq_5_7_cantin/nesp_twq_5_7_bleaching_surveys/BaseLayers/BaseLayers/TS_AIMS_NESP_Torres_Strait_Features_V1b_with_GBR_Features.shp")
G=G[G.LABEL_ID.notna()&(G.LABEL_ID!="99-000")].to_crs(4326)
G["k"]=G.LABEL_ID.str.lower()

#Aerial Site_ID -> reef key (as 04)
S=pd.read_csv("../../data/gbr/coracle_additions_surveys.csv")
S=S[S.survey_type=="aerial"]
H=pd.read_csv("../../data/gbr/gbr_bleaching_harmonised.csv",low_memory=False,usecols=["source_id","site_id_source"]).set_index("source_id")
first=S.source_ids.str.split(";").str[0]
S=S.assign(k=H.site_id_source.reindex(first).values)
S["k"]=S.k.astype(str).str.replace(r"S$","",regex=True).str.lower()
R=S.groupby("Site_ID").agg(k=("k","first"),lat=("Latitude_Degrees","mean"),lon=("Longitude_Degrees","mean"),n_obs=("k","size")).reset_index()
assert S.groupby("Site_ID").k.nunique().max()==1

#Outline per reef: union of its Reef polygons, else of all its features
reef=G[G.LEVEL_1=="Reef"].dissolve("k").geometry
anyf=G.dissolve("k").geometry
geom=reef.reindex(R.k)
geom=gpd.GeoSeries(np.where(geom.isna(),anyf.reindex(R.k).values,geom.values),crs=4326)
R["outline"]=np.where(reef.reindex(R.k).notna().values,"reef",np.where(geom.notna().values,"other feature","none"))
R=gpd.GeoDataFrame(R,geometry=geom.values,crs=4326)

alb=R.to_crs(3577)
has=alb.geometry.notna()
R["area_km2"]=np.where(has,alb.geometry.area/1e6,np.nan)
def maxdim(g):
	if g is None:
		return np.nan
	x,y=g.minimum_rotated_rectangle.exterior.coords.xy
	return max(np.hypot(np.diff(x),np.diff(y)))/1e3
R["max_dim_km"]=[maxdim(g) for g in alb.geometry]
pts=gpd.GeoSeries(gpd.points_from_xy(R.lon,R.lat),crs=4326).to_crs(3577)
R["point_to_outline_km"]=np.where(has,pts.distance(alb.geometry,align=False)/1e3,np.nan)

#CoralTemp cells intersected by each outline (cell edges at multiples of 0.05 deg)
F=pd.read_csv("../../../data/forecast_locations.csv")
F["cell"]=(np.floor(F.lat/0.05).astype(int)).astype(str) + "_" + (np.floor(F.lon/0.05).astype(int)).astype(str)
F=F.drop_duplicates("cell").set_index("cell").coord_id
rows=[]
for sid,g in zip(R.Site_ID,R.geometry):
	if g is None:
		continue
	x0,y0,x1,y1=g.bounds
	for i in range(int(np.floor(y0/0.05)),int(np.floor(y1/0.05))+1):
		for j in range(int(np.floor(x0/0.05)),int(np.floor(x1/0.05))+1):
			c=box(j*0.05,i*0.05,(j+1)*0.05,(i+1)*0.05)
			if g.intersects(c):
				rows.append(dict(Site_ID=sid,cell=str(i) + "_" + str(j),frac_outline=g.intersection(c).area/g.area))
C=pd.DataFrame(rows)
C["coord_id"]=F.reindex(C.cell).values
R=R.merge(C.groupby("Site_ID").agg(n_cells=("cell","size"),n_cells_forecast=("coord_id","count")),on="Site_ID",how="left")
R["n_cells"]=R.n_cells.fillna(0).astype(int)
R["n_cells_forecast"]=R.n_cells_forecast.fillna(0).astype(int)
#Cell used for the observation's DHW (05: nearest forecast location)
used=S.groupby("Site_ID").coord_id.first()
C["used"]=C.coord_id==used.reindex(C.Site_ID).values

pd.DataFrame(R.drop(columns="geometry")).to_csv("data/aerial_footprint.csv",index=False)
C.to_csv("data/aerial_footprint_cells.csv",index=False)
print("Aerial reefs:",len(R),"; outline:",R.outline.value_counts().to_dict())
print(R[["area_km2","max_dim_km","point_to_outline_km","n_cells","n_cells_forecast"]].describe(percentiles=[0.25,0.5,0.75,0.9,0.95]).round(2).to_string())
for t in [5,10,20]:
	print("max dimension <=",t,"km:",int((R.max_dim_km<=t).sum()),"reefs,",int(R.n_obs[R.max_dim_km<=t].sum()),"obs")
print("cells:",R.n_cells.value_counts().sort_index().to_dict())
print("used cell inside outline cells:",int(C.used.groupby(C.Site_ID).any().sum()),"of",C.Site_ID.nunique())
