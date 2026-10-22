import numpy as np
import pandas as pd
import xarray as xr
import pyarrow.dataset as ds
from coracle_utils import *

#Map Coracle bleaching sites (those with GMT-slopes) to the nearest forecast location (coord_id),
#and attach region (impact models), |lat| and the CRW MMM at the forecast location

Sites=load_coracle_sites()
slopes=xr.open_dataset(SLOPES_FILE)
Sites=Sites.loc[Sites.Site_ID.isin(slopes.Site_ID.values)].reset_index(drop=True)
print(str(len(Sites)) + " sites with GMT-slopes")

#Forecast locations, from one DHW initialization (same 74,338 locations in all)
coords=ds.dataset(FORECAST_DIR + "dhw/initialization=2026-10").to_table(
	columns=["coord_id","lon","lat"],filter=(ds.field("member")==0)&(ds.field("lead_month")==1)).to_pandas()
coords=coords.drop_duplicates("coord_id").sort_values("coord_id").reset_index(drop=True)
print(str(len(coords)) + " forecast locations")

#Nearest forecast location (degrees, longitude scaled by cos(lat)); TODO: use reef_site_locations.csv for MERMAID sites once available
coslat=np.cos(np.deg2rad(Sites.Latitude_Degrees.values))[:,np.newaxis]
nearest=[]
dists=[]
for i in range(0,len(Sites),500):
	dlon=(coords.lon.values[np.newaxis,:]-Sites.Longitude_Degrees.values[i:i+500,np.newaxis]+180)%360-180
	dlat=coords.lat.values[np.newaxis,:]-Sites.Latitude_Degrees.values[i:i+500,np.newaxis]
	d=np.hypot(dlon*coslat[i:i+500],dlat)
	nearest.append(np.argmin(d,axis=1))
	dists.append(np.min(d,axis=1))
nearest=np.concatenate(nearest)
Sites["coord_id"]=coords.coord_id.values[nearest]
Sites["coord_lon"]=coords.lon.values[nearest]
Sites["coord_lat"]=coords.lat.values[nearest]
Sites["dist_deg"]=np.concatenate(dists)
Sites["abs_lat"]=np.abs(Sites.Latitude_Degrees)

print("Distance to forecast location (deg) quantiles 50/90/99/100%:",np.quantile(Sites.dist_deg,[.5,.9,.99,1]).round(3))
print(str((Sites.dist_deg>0.05).sum()) + " sites further than 0.05 deg:")
print(Sites.loc[Sites.dist_deg>0.05,["Site_ID","Latitude_Degrees","Longitude_Degrees","Country_Name","dist_deg"]])

#Regions used for the impact models (07_regional_impact_models.R)
region_map=pd.read_csv("model_outputs/region_map.csv")
region_map=region_map.drop_duplicates("Ecoregion_Name")[["Ecoregion_Name","region"]]
Sites=Sites.merge(region_map,how="left",on="Ecoregion_Name")
Sites.loc[Sites.region.isnull(),"region"]="Other"
print(Sites.region.value_counts())

#CRW maximum monthly mean at the forecast location (nearest cell with SST)
MM=xr.open_dataset(CORACLE_DIR + "ct5km_climatology_v3.1.nc")
MMM=MM.sst_clim_mmm[0,...].load()
cells=[sel_nearest_valid(MMM,lat=la,lon=lo) for la,lo in zip(Sites.coord_lat,Sites.coord_lon)]
Sites["MMM"]=[float(c) for c in cells]
#CoralTemp cell used (also used to extract observed hotspots before initialization)
Sites["ct_lat"]=[float(c.lat) for c in cells]
Sites["ct_lon"]=[float(c.lon) for c in cells]

#Exclude sites without a nearby forecast location
Sites["use"]=Sites.dist_deg<0.1

Sites.to_csv("data/sites_map.csv",index=False)
