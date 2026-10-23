import numpy as np
import pandas as pd
import xarray as xr
import glob
import os
import sys
from coracle_utils import *

#Observed CoralTemp DHW for forecast verification, at the forecast locations of one parquet part
#(locations with GMT-slopes, as in the forecast products):
# - obs: monthly maximum of daily DHW (Coral Reef Watch definition, as 05), complete months only
# - pers: persistence baseline for each initialization (1st of month) and lead month 1-7: the DHW
#   that results if no further heat accumulates after initialization (hotspots set to 0), i.e. the
#   skill obtainable from heat already observed before initialization
# - clim4/clim8: climatological frequency of monthly DHW >= 4/8 per calendar month (1985-2024)
#Daily hotspots: yearly files of 17 (1985-2025-10) and the per-day store of 04 (from 2025-11).
#Usage: python 22_obs_dhw_pixels.py <part>

part=int(sys.argv[1])
ids=xr.open_dataarray(PIXEL_DIR + "slopes_central_part" + str(part) + ".nc").coord_id.values

#Daily hotspots
#Load each yearly file before selecting (selecting a non-contiguous set of locations directly from
#the file on GPFS is extremely slow)
H=[xr.open_dataarray(PIXEL_DIR + "hotspot_" + str(y) + ".nc").load().sel(coord_id=ids) for y in range(1985,2026)]
days=sorted(glob.glob(PIXEL_DIR + "obs_hotspot/hs_pixels_*.nc"))
for f in days:
	d=xr.open_dataarray(f).load().sel(Site_ID=ids).rename(Site_ID="coord_id")
	H.append(d.expand_dims(time=[pd.Timestamp(f[-11:-3])]))
H=xr.concat(H,dim="time").sortby("time")
H=H.sel(time=~H.get_index("time").duplicated())
dates=pd.date_range(H.time.values[0],H.time.values[-1],freq="D")
H=H.reindex(time=dates)
print("Part " + str(part) + ": " + str(len(ids)) + " locations, " + str(len(dates)) + " days to " + str(dates[-1].date())
	+ ", missing days: " + str(int(H.isnull().all("coord_id").sum())))
h=np.nan_to_num(H.values.astype(np.float64))

#Cumulative hotspots >1, C[k] = sum over the first k days
C=np.concatenate((np.zeros((1,h.shape[1])),np.cumsum(np.where(h>1,h,0),axis=0)),axis=0)
def dhw_window(end,start_excl):
	"""DHW on days end (index) summing hotspots on days max(end-83, .)..min(end, start_excl-1)."""
	bot=end-83
	#Window entirely after initialization: nothing accumulated (top clamped to bot)
	top=np.maximum(np.minimum(end,start_excl-1)+1,bot)
	out=(C[np.maximum(top,0)]-C[np.maximum(bot,0)])/7
	out[bot<0]=np.nan
	return out

#Observed monthly maximum DHW, complete months only
dhw=np.full(h.shape,np.nan)
dhw[83:]=(C[84:]-C[:-84])/7
del h
months=dates.to_period("M")
umonths=months.unique()
if dates[-1]!=dates[-1]+pd.offsets.MonthEnd(0):
	umonths=umonths[:-1]
obs=np.stack([np.nanmax(dhw[months==m],axis=0) if np.isfinite(dhw[months==m]).any() else np.full(dhw.shape[1],np.nan) for m in umonths])

#Persistence baseline per initialization and lead month
inits=pd.period_range("1985-01",dates[-1].strftime("%Y-%m"),freq="M")
pers=np.full((len(inits),7,len(ids)),np.nan,dtype=np.float32)
day_index=pd.Series(np.arange(len(dates)),index=dates)
for i,init in enumerate(inits):
	i0=day_index.get(init.start_time,None)
	if i0 is None:
		continue
	for l in range(7):
		m=init+l
		mdays=pd.date_range(m.start_time,m.end_time.normalize(),freq="D")
		idx=day_index.reindex(mdays).dropna().astype(int).values
		if len(idx)==0:
			continue
		v=dhw_window(idx[:,None],np.full((len(idx),1),i0))
		with np.errstate(all="ignore"):
			pers[i,l]=np.nanmax(v,axis=0)

#Climatological frequency of DHW >= 4/8 per calendar month (1985-2024)
cal=np.array([m.month for m in umonths])
yrs=np.array([m.year for m in umonths])
clim={t:np.stack([np.nanmean(obs[(cal==c)&(yrs<=2024)]>=t,axis=0) for c in range(1,13)]) for t in [4,8]}

out=xr.Dataset({"obs":(("month","coord_id"),obs.astype(np.float32)),
		"pers":(("init","lead_month","coord_id"),pers),
		"clim4":(("calmonth","coord_id"),clim[4].astype(np.float32)),
		"clim8":(("calmonth","coord_id"),clim[8].astype(np.float32))},
	coords={"month":umonths.to_timestamp(),"init":inits.to_timestamp(),"lead_month":np.arange(1,8),
		"coord_id":ids,"calmonth":np.arange(1,13)})
out.attrs={"last_day":str(dates[-1].date()),"dhw":"hotspots >1 summed over 84 days / 7, monthly max"}
out.to_netcdf(PIXEL_DIR + "obs_dhw_monthly_part" + str(part) + ".nc")
print("Saved; obs months " + str(umonths[0]) + " to " + str(umonths[-1]) + ", median monthly DHW max: " + str(float(np.nanmedian(obs))))
