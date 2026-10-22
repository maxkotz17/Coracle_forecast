import numpy as np
import pandas as pd
import xarray as xr
import os
import sys
from coracle_utils import *

#Observed CoralTemp hotspots for the 84 days before a forecast initialization, at the CoralTemp
#cells of each site (data/sites_map.csv). Needed so that DHW in the first forecast months includes
#heat already accumulated, and so that the counterfactual can also be applied to those days.
#
#PLACEHOLDER: 2026 CoralTemp is not yet on the HPC, so source="placeholder_2025" uses the same
#calendar days one year (365 days) earlier. Once the real data are available, set
#PREINIT_SOURCE="coraltemp" (and HOTSPOT_OBS_DIR if they live elsewhere) and rerun 05 onwards.

PREINIT_SOURCE="placeholder_2025"
NDAYS=84

def preinit_dates(init):
	init=pd.Timestamp(init + "-01")
	return pd.date_range(init-pd.Timedelta(days=NDAYS),init-pd.Timedelta(days=1),freq="D")

def extract_hotspot(dates,Sites):
	months=np.unique(dates.strftime("%Y%m"))
	lats=xr.DataArray(Sites.ct_lat.values,dims="site")
	lons=xr.DataArray(Sites.ct_lon.values,dims="site")
	out=[]
	for m in months:
		with xr.open_dataset(HOTSPOT_OBS_DIR + "hotspot_" + m + ".nc") as x:
			h=x.hotspot.sel(time=x.time.dt.floor("D").isin(dates.values))
			out.append(h.sel(lat=lats,lon=lons,method="nearest").load())
	out=xr.concat(out,dim="time")
	out["time"]=out.time.dt.floor("D")
	return out

def get_preinit_hotspot(init,Sites,source=PREINIT_SOURCE):
	"""Daily hotspot (time=84, site) before initialization init ('YYYY-MM'), cached in data/."""
	cache="data/preinit_hotspot_" + init + "_" + source + ".nc"
	if os.path.exists(cache):
		return xr.open_dataarray(cache)
	dates=preinit_dates(init)
	if source=="placeholder_2025":
		src_dates=dates-pd.Timedelta(days=365)
	elif source=="coraltemp":
		src_dates=dates
	else:
		raise ValueError("Unknown preinit source " + source)
	h=extract_hotspot(src_dates,Sites)
	if len(h.time)!=NDAYS:
		raise ValueError("Expected " + str(NDAYS) + " days of observed hotspots, found " + str(len(h.time)))
	#Label with the target (pre-initialization) dates
	h["time"]=dates
	h=h.assign_coords(Site_ID=("site",Sites.Site_ID.values))
	h.attrs["preinit_source"]=source
	h.name="hotspot"
	h.to_netcdf(cache)
	return h

if __name__=="__main__":
	Sites=pd.read_csv("data/sites_map.csv")
	Sites=Sites.loc[Sites.use].reset_index(drop=True)
	h=get_preinit_hotspot(sys.argv[1],Sites)
	print(h)
	print("NaN fraction:",float(h.isnull().mean()),", min/max:",float(h.min()),float(h.max()))
