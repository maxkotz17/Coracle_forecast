import numpy as np
import pandas as pd
import xarray as xr
import pyarrow.dataset as ds
import importlib
import os
import sys
from coracle_utils import *
preinit=importlib.import_module("04_preinit_obs")

#Factual and counterfactual DHW from bias-corrected SEAS5 SST forecasts at the Coracle sites.
#Counterfactual: hotspot - slope(dayofyear,site) * dGMT, in N_REAL realisations (member x slope sample), with slopes the Coracle GMT-regression
#slopes and dGMT the current smoothed GMT anomaly relative to 1940-1969 (02_GMT_delta.py), applied
#to both the observed days before initialization and the forecast days.
#Usage: python 05_forecast_cf_DHW.py <init YYYY-MM> [dGMT end year, default 2025]

init=sys.argv[1]
endyr=int(sys.argv[2]) if len(sys.argv)>2 else 2025

Sites=pd.read_csv("data/sites_map.csv")
Sites=Sites.loc[Sites.use].reset_index(drop=True)
nsite=len(Sites)

dGMT=pd.read_csv("data/dGMT.csv").set_index("end_year").loc[endyr,"dGMT"]
print("dGMT = " + str(round(dGMT,3)) + " (end year " + str(endyr) + ")")

#GMT-slopes (sample, dayofyear 1-365, site): bootstrap samples (03_bootstrap_slopes.py) if available, else central
if os.path.exists(SLOPES_BOOT_FILE):
	slopes_file=SLOPES_BOOT_FILE
	slopes=xr.open_dataarray(SLOPES_BOOT_FILE).load()
else:
	slopes_file=SLOPES_FILE
	slopes=xr.open_dataset(SLOPES_FILE).slope.expand_dims(sample=[0])
#Sites with missing CoralTemp hotspots have no bootstrap slopes (dropped as in Coracle 07)
Sites=Sites.loc[Sites.Site_ID.isin(slopes.Site_ID.values)].reset_index(drop=True)
nsite=len(Sites)
slopes=slopes.sel(Site_ID=Sites.Site_ID.values).transpose("sample","dayofyear","Site_ID").values
print("Slopes: " + slopes_file + " (" + str(slopes.shape[0]) + " samples)")

#Forecast SST at the sites' forecast locations
coord_ids=np.unique(Sites.coord_id.values)
sst=ds.dataset(FORECAST_DIR + "sst/initialization=" + init).to_table(
	columns=["coord_id","member","lead","date","sst"],filter=ds.field("coord_id").isin(coord_ids)).to_pandas()
members=np.sort(sst.member.unique())
leads=np.sort(sst.lead.unique())
dates=pd.DatetimeIndex(np.sort(sst.date.unique()))
print(init + ": " + str(len(members)) + " members, " + str(len(leads)) + " days, " + str(len(coord_ids)) + " locations")

#Array (member, lead, coord) -> (member, lead, site)
arr=np.full((len(members),len(leads),len(coord_ids)),np.nan,dtype=np.float32)
arr[np.searchsorted(members,sst.member.values),np.searchsorted(leads,sst.lead.values),
	np.searchsorted(coord_ids,sst.coord_id.values)]=sst.sst.values
del sst
site_idx=np.searchsorted(coord_ids,Sites.coord_id.values)
hotspot_fc=arr[:,:,site_idx]-Sites.MMM.values[np.newaxis,np.newaxis,:]
del arr

#Observed hotspots before initialization, prepended for every member
h_obs=preinit.get_preinit_hotspot(init,Sites)
pre_source=h_obs.attrs["preinit_source"]
h_obs=np.broadcast_to(h_obs.transpose("time","site").values[np.newaxis,...],(len(members),preinit.NDAYS,nsite))
hotspot=np.concatenate((h_obs,hotspot_fc),axis=1)
alldates=pd.DatetimeIndex(np.concatenate((preinit.preinit_dates(init).values,dates.values)))

#Counterfactual shift by day of year (dayofyear 366 -> 365, as for Coracle's leap days)
doy=np.minimum(alldates.dayofyear.values,365)

def daily_DHW(h):
	#Coral Reef Watch DHW (as calc_DHW): hotspots >1 summed over the previous 84 days / 7
	h=np.where(h>1,h,0)
	c=np.cumsum(h,axis=1)
	c=np.concatenate((np.zeros_like(c[:,:1]),c),axis=1)
	out=np.full(h.shape,np.nan,dtype=np.float32)
	out[:,83:]=(c[:,84:]-c[:,:-84])/7
	return out

def monthly_max(dhw):
	#Highest daily DHW in each calendar month of the forecast (forecast days only)
	fc=dhw[:,preinit.NDAYS:]
	months=dates.to_period("M")
	umonths=months.unique()
	#Drop a final month only partly covered by the forecast (as in the provided DHW)
	if dates[-1]!=dates[-1]+pd.offsets.MonthEnd(0):
		umonths=umonths[:-1]
	return np.stack([np.nanmax(fc[:,months==m],axis=1) for m in umonths],axis=1),umonths

DHW_fact,umonths=monthly_max(daily_DHW(hotspot))
#Counterfactual realisations: each pairs one ensemble member with one slope bootstrap sample
#(independent uncertainty sources, combined rather than fully crossed)
member_idx,sample_idx=realisation_map(len(members),slopes.shape[0])
DHW_cf=np.full((N_REAL,)+DHW_fact.shape[1:],np.nan,dtype=np.float32)
for smp in np.unique(sample_idx):
	r=np.where(sample_idx==smp)[0]
	DHW_cf[r]=monthly_max(daily_DHW(hotspot[member_idx[r]]-(slopes[smp,doy-1,:]*dGMT)[np.newaxis,...]))[0]

out=xr.Dataset({"DHW_fact":(("member","lead_month","Site_ID"),DHW_fact),
		"DHW_cf":(("real","lead_month","Site_ID"),DHW_cf)},
	coords={"real":np.arange(N_REAL),"member_idx":("real",member_idx),"sample_idx":("real",sample_idx),
		"member":members,"lead_month":np.arange(1,len(umonths)+1),"Site_ID":Sites.Site_ID.values,
		"month":("lead_month",umonths.to_timestamp()),"region":("Site_ID",Sites.region.values),
		"abs_lat":("Site_ID",Sites.abs_lat.values),"lat":("Site_ID",Sites.Latitude_Degrees.values),
		"lon":("Site_ID",Sites.Longitude_Degrees.values)})
out.attrs={"initialization":init,"dGMT":dGMT,"dGMT_end_year":endyr,"preinit_source":pre_source,
	"slopes":slopes_file}

#Consistency check against the provided DHW (same locations; only meaningful for early leads once
#the pre-initialization data are the real observations)
dhw=ds.dataset(FORECAST_DIR + "dhw/initialization=" + init).to_table(
	columns=["coord_id","member","lead_month","dhw"],filter=ds.field("coord_id").isin(coord_ids)).to_pandas()
ref=np.full((len(members),len(umonths),len(coord_ids)),np.nan,dtype=np.float32)
ref[np.searchsorted(members,dhw.member.values),dhw.lead_month.values-1,np.searchsorted(coord_ids,dhw.coord_id.values)]=dhw.dhw.values
ref=ref[:,:,site_idx]
diff=np.abs(DHW_fact-ref)
print("Factual DHW vs provided DHW, by lead month (preinit source: " + pre_source + "):")
print(pd.DataFrame({"lead_month":out.lead_month.values,"median_abs_diff":np.nanmedian(diff,axis=(0,2)),
	"p99_abs_diff":np.nanpercentile(diff,99,axis=(0,2)),"max_abs_diff":np.nanmax(diff,axis=(0,2))}).round(3))
out["DHW_provided"]=(("member","lead_month","Site_ID"),ref)

os.makedirs(OUT_DIR,exist_ok=True)
fname=OUT_DIR + "DHW_sites_" + init + "_dGMT" + str(endyr) + "_" + pre_source + ".nc"
out.to_netcdf(fname)
print("Saved " + fname)
