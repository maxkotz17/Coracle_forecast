import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

#Location table for all forecast locations (coord_id 1-74,338), mirroring data/sites_map.csv so the
#site pipeline can run on them (Site_ID = coord_id): CoralTemp cell used (own cell, or nearest cell
#with SST), CRW MMM there, MEOW-based region (15_meow_regions.py) and parquet part.

locs=pd.read_csv("data/location_regions.csv")
MMM=xr.open_dataset(CORACLE_DIR + "ct5km_climatology_v3.1.nc").sst_clim_mmm[0,...].load()
lat0=float(MMM.lat[0])
lon0=float(MMM.lon[0])

#Own CoralTemp cell by index arithmetic on the regular 0.05 deg grid (latitude descending)
iy=np.rint((lat0-locs.lat.values)/0.05).astype(int)
ix=np.rint((locs.lon.values-lon0)/0.05).astype(int)%MMM.sizes["lon"]
vals=MMM.values[iy,ix]
own_valid=np.isfinite(vals)
print(str((~own_valid).sum()) + " locations in CoralTemp land cells, using nearest cell with SST")

ct_lat=MMM.lat.values[iy].astype(float)
ct_lon=MMM.lon.values[ix].astype(float)
for i in np.where(~own_valid)[0]:
	c=sel_nearest_valid(MMM,lat=locs.lat.values[i],lon=locs.lon.values[i])
	vals[i]=float(c)
	ct_lat[i]=float(c.lat)
	ct_lon[i]=float(c.lon)
iy=np.rint((lat0-ct_lat)/0.05).astype(int)
ix=np.rint((ct_lon-lon0)/0.05).astype(int)%MMM.sizes["lon"]

out=pd.DataFrame({"Site_ID":locs.coord_id,"coord_id":locs.coord_id,
	"Latitude_Degrees":locs.lat,"Longitude_Degrees":locs.lon,"coord_lat":locs.lat,"coord_lon":locs.lon,
	"ECOREGION":locs.ECOREGION,"region":locs.region,"abs_lat":np.abs(locs.lat),
	"MMM":vals,"ct_lat":ct_lat,"ct_lon":ct_lon,"ct_iy":iy,"ct_ix":ix,"ct_own_valid":own_valid,
	"part":(locs.coord_id-1)//10000+1,"use":True})
print("NaN MMM:",int(np.isnan(out.MMM).sum()))
print(out.groupby("part").size())
out.to_csv("data/pixel_map.csv",index=False)
