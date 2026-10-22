import numpy as np
import pandas as pd
import xarray as xr
import os
import sys
import glob
from coracle_utils import *

#Observed CoralTemp hotspots for the 84 days before a forecast initialization, at the CoralTemp
#cells of each site (data/sites_map.csv). Needed so that DHW in the first forecast months includes
#heat already accumulated, and so that the counterfactual can also be applied to those days.
#
#source="coraltemp": observed hotspots for the actual days (daily files from 2025-11 downloaded to
#CORALTEMP_DAILY_DIR). source="placeholder_2025": the same calendar days one year (365 days)
#earlier, used before the 2026 data were available.

PREINIT_SOURCE="coraltemp"
NDAYS=84

def preinit_dates(init):
	init=pd.Timestamp(init + "-01")
	return pd.date_range(init-pd.Timedelta(days=NDAYS),init-pd.Timedelta(days=1),freq="D")

#Extracted daily hotspots at all mapped sites, one small file per day: each day is extracted once
#and reused by every initialization
DAY_DIR=OUT_DIR + "obs_hotspot_sites/"

def day_file(d):
	return DAY_DIR + "hs_sites_" + d.strftime("%Y%m%d") + ".nc"

def all_sites():
	Sites=pd.read_csv("data/sites_map.csv")
	return Sites.loc[Sites.use].reset_index(drop=True)

def extract_days(dates):
	"""Extract (once) the observed hotspot at all mapped sites for each date. Monthly esarchive
	files (to 2025-10) where available, otherwise daily downloads (from 2025-11)."""
	dates=pd.DatetimeIndex([d for d in dates if not os.path.exists(day_file(d))])
	if len(dates)==0:
		return
	os.makedirs(DAY_DIR,exist_ok=True)
	Sites=all_sites()
	lats=xr.DataArray(Sites.ct_lat.values,dims="Site_ID")
	lons=xr.DataArray(Sites.ct_lon.values,dims="Site_ID")
	for m in np.unique(dates.strftime("%Y%m")):
		mdates=dates[dates.strftime("%Y%m")==m]
		monthly=HOTSPOT_OBS_DIR + "hotspot_" + m + ".nc"
		if os.path.exists(monthly):
			files=[monthly]
		else:
			files=[CORALTEMP_DAILY_DIR + "ct5km_hs_v3.1_" + d + ".nc" for d in mdates.strftime("%Y%m%d")]
			missing=[f for f in files if not os.path.exists(f)]
			if missing:
				raise FileNotFoundError(str(len(missing)) + " daily CoralTemp files missing, e.g. " + missing[0])
		for f in files:
			with xr.open_dataset(f) as x:
				#Load each day's global field, then select sites in memory (pointwise selection
				#directly from the compressed files is extremely slow)
				for t in x.time.values[x.time.dt.floor("D").isin(mdates.values)]:
					h=x.hotspot.sel(time=t).load().sel(lat=lats,lon=lons,method="nearest")
					h=h.drop_vars(["lat","lon","time"]).assign_coords(Site_ID=Sites.Site_ID.values)
					h.name="hotspot"
					h.to_netcdf(day_file(pd.Timestamp(t).floor("D")))
		print("Extracted " + m)

def get_preinit_hotspot(init,Sites,source=PREINIT_SOURCE):
	"""Daily hotspot (time=84, site) before initialization init ('YYYY-MM') at Sites."""
	dates=preinit_dates(init)
	if source=="placeholder_2025":
		src_dates=dates-pd.Timedelta(days=365)
	elif source=="coraltemp":
		src_dates=dates
	else:
		raise ValueError("Unknown preinit source " + source)
	extract_days(src_dates)
	h=xr.concat([xr.open_dataarray(day_file(d)).sel(Site_ID=Sites.Site_ID.values) for d in src_dates],dim="time")
	#Label with the target (pre-initialization) dates
	h=h.assign_coords(time=dates).rename({"Site_ID":"site"}).assign_coords(Site_ID=("site",Sites.Site_ID.values))
	h.attrs["preinit_source"]=source
	h.name="hotspot"
	return h

if __name__=="__main__":
	#Extract all available days from a start date (default 2025-11-01), or the days needed for one init
	if sys.argv[1]=="all":
		start=sys.argv[2] if len(sys.argv)>2 else "2025-11-01"
		avail=sorted(glob.glob(CORALTEMP_DAILY_DIR + "ct5km_hs_v3.1_*.nc"))
		end=pd.Timestamp(avail[-1][-11:-3])
		extract_days(pd.date_range(start,end,freq="D"))
	else:
		h=get_preinit_hotspot(sys.argv[1],all_sites())
		print(h)
		print("NaN fraction:",float(h.isnull().mean()),", min/max:",float(h.min()),float(h.max()))
