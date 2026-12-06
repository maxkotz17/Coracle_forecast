import numpy as np
import pandas as pd
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from coracle_utils import FORECAST_PROVINCES,reef_weights

#Shared base map of the main-text forecast / attribution maps (92, 93; user 2026-11-13): Coracle convention (Equal Earth, light grey
#land, white ocean, cropped 40S-40N with an outline along the projection edge), centred on 160E so that the map edge (20W) runs
#through the Atlantic and Africa stays whole. 12's older maps keep the 180 centring.
CENTRAL=160
proj=ccrs.EqualEarth(central_longitude=CENTRAL)
data_crs=ccrs.PlateCarree()
NOFC_COLOR=(0.55,0.55,0.55,1)

def base_map(ax):
	ax.set_global()
	ax.spines["geo"].set_visible(False)
	ax.add_feature(cfeature.LAND,facecolor="0.88",edgecolor="none",zorder=1)
	ax.add_feature(cfeature.COASTLINE,linewidth=0.3,zorder=1)
	ax.set_ylim(proj.transform_point(CENTRAL,-40,data_crs)[1],proj.transform_point(CENTRAL,40,data_crs)[1])
	lat=np.linspace(-40,40,200)
	lon=np.linspace(-179.999,179.999,400)
	xs=np.concatenate([lon,np.full(lat.size,179.999),lon[::-1],np.full(lat.size,-179.999)])
	ys=np.concatenate([np.full(lon.size,-40),lat,np.full(lon.size,40),lat[::-1]])
	pts=proj.transform_points(ccrs.PlateCarree(central_longitude=CENTRAL),xs,ys)
	ax.plot(pts[:,0],pts[:,1],color="k",lw=0.6,zorder=10,clip_on=False)

def nonforecast_locations(res=0.25,provinces=FORECAST_PROVINCES):
	"""Coral reef locations (Coral/Algae area > 0, as the forecast cells; user 2026-12-06) outside the provinces of the product shown (default: Red Sea & Arabia, Central
	Pacific, Tropical Eastern Pacific; SEVERE_PROVINCES: also the NW Pacific), binned to res degrees as the forecast maps."""
	L=pd.read_csv("data/location_regions.csv")
	L=L[~L.region.isin(provinces)&(reef_weights(L.coord_id.values)>0)]
	return pd.DataFrame({"lat":np.floor(L.lat/res)*res+res/2,"lon":np.floor(L.lon/res)*res+res/2}).drop_duplicates()

def nonforecast_dots(ax,s=0.5,provinces=FORECAST_PROVINCES):
	N=nonforecast_locations(provinces=provinces)
	ax.scatter(N.lon,N.lat,color=NOFC_COLOR,s=s,lw=0,transform=data_crs,zorder=2)
