import sys
import os
import numpy as np
import pandas as pd
import xarray as xr
import pyarrow.dataset as ds
from coracle_utils import *

#Diagnostics for the high counterfactual exposure in East Africa: the counterfactual hotspot over the forecast window
#decomposes into climatological hotspot + forecast anomaly - attribution shift (East Africa = Western Indian Ocean coral
#reef province since 2026-11-04). Per region (data/pixel_map.csv, used
#locations; unweighted means over locations) and forecast month (initialization INIT, lead months 1-7):
# - shift: attribution shift = GMT-regression slope (central, 18) x dGMT (data/dGMT.csv, end year 2025), monthly mean
# - clim / clim_recent: observed CoralTemp monthly-mean hotspot (SST - MMM), mean 1985-2024 / 2015-2024 (48)
# - fc_anom: forecast monthly-mean hotspot (SST - MMM) minus clim, per member (51)
# - event anomalies: observed monthly anomalies (vs clim) in the same calendar months of the El Nino events 1997/98,
#   2009/10, 2015/16, 2023/24
# - interannual SD of monthly-mean SST: observed (CoralTemp, same target years as the hindcasts) vs hindcast single
#   members (49), per initialization month and lead; regional medians over locations of each SD and of their ratio
#Outputs (OUT_DIR/ea_diagnostics/): monthly.csv (region, lead_month, target, quantity, member/event, value),
#pixels.csv (per location and forecast month: shift, clim, ensemble-median fc_anom), sd.csv. Copy to local
#data/ea_diagnostics/ for 51_plot_east_africa_diagnostics.py. Usage: python 50_east_africa_diagnostics.py [init]
#(HPC, after 48 and 49 for all parts; SLURM).

INIT=sys.argv[1] if len(sys.argv)>1 else "2026-10"
NLEAD=7
OUT=OUT_DIR + "ea_diagnostics/"
os.makedirs(OUT,exist_ok=True)
P=pd.read_csv("data/pixel_map.csv")
#Used locations = those with central slopes (73,064; locations with recurring CoralTemp gaps have none)
S=xr.concat([xr.open_dataset(PIXEL_DIR + "slopes_central_part" + str(k) + ".nc").slope for k in range(1,9)],dim="coord_id")
#Forecast coral reef provinces only (user 2026-11-04, as the forecasts: coracle_utils.FORECAST_PROVINCES; region = coral
#reef province of data/pixel_map.csv, 70); "All" = these provinces
P=P[P.use&P.coord_id.isin(S.coord_id.values)&forecast_cells(P.coord_id.values,P.region.values)]     #cells with Coral/Algae (user 2026-12-06)
P=P.sort_values("coord_id").reset_index(drop=True)
cid=P.coord_id.values
dgmt=pd.read_csv("data/dGMT.csv").set_index("end_year").dGMT[2025]
init=pd.Period(INIT,"M")
targets=[init+l for l in range(NLEAD)]
tmonth=np.array([t.month for t in targets])

#Observed monthly hotspot (year, month, coord) and climatologies
O=xr.open_dataarray(PIXEL_DIR + "obs_hotspot_monthly_1985_2024.nc").sel(coord_id=cid).load()
clim=O.mean("year").values
clim_recent=O.sel(year=slice(2015,2024)).mean("year").values

#Attribution shift per month (slope per day of year, non-leap calendar)
S=S.sel(coord_id=cid).load()
doy_month=pd.date_range("2027-01-01","2027-12-31").month.values
shift=np.stack([S.values[doy_month==m].mean(0) for m in range(1,13)])*dgmt

#Forecast monthly-mean hotspot per location, member and lead month
mmm=P.MMM.values
lookup=np.full(pd.read_csv("data/pixel_map.csv",usecols=["coord_id"]).coord_id.max()+1,-1)     #every location of the forecast files, not only the cells used
lookup[cid]=np.arange(len(cid))
NMEM=51
fc=np.full((NLEAD,len(cid),NMEM),np.nan)
s=np.zeros(fc.size)
n=np.zeros(fc.size,np.int64)
for k in range(1,9):
	#Read in record batches (low memory)
	f=FORECAST_DIR + "sst/initialization=" + INIT + "/part-0" + str(k) + ".parquet"
	for B in ds.dataset(f).to_batches(columns=["coord_id","member","date","sst"],batch_size=4_000_000):
		ci=lookup[B.column("coord_id").to_numpy(zero_copy_only=False)]
		mem=B.column("member").to_numpy(zero_copy_only=False)
		tm=B.column("date").to_numpy(zero_copy_only=False).astype("datetime64[D]").astype("datetime64[M]").astype(np.int64)
		lm=tm-(init.year-1970)*12-(init.month-1)
		ok=(lm>=0)&(lm<NLEAD)&(ci>=0)&(mem<NMEM)
		key=(lm[ok]*len(cid)+ci[ok])*NMEM+mem[ok]
		s+=np.bincount(key,weights=B.column("sst").to_numpy(zero_copy_only=False)[ok],minlength=fc.size)
		n+=np.bincount(key,minlength=fc.size)
	print("forecast part",k,"done",flush=True)
s=s.reshape(fc.shape)
n=n.reshape(fc.shape)
ndays=np.array([t.days_in_month for t in targets])[:,None,None]
sel=n==ndays
fc[sel]=(s/np.maximum(n,1))[sel]
fc_hot=fc-mmm[None,:,None]
fc_anom=fc_hot-clim[tmonth-1][:,:,None]

#Observed anomalies in past El Nino events (same calendar months as the forecast window)
events={"1997/98":1997,"2009/10":2009,"2015/16":2015,"2023/24":2023}
ev={}
for name,y0 in events.items():
	ev[name]=np.stack([O.sel(year=y0 + (init.month-1+l)//12,month=(init.month-1+l)%12+1).values-clim[(init.month-1+l)%12] for l in range(NLEAD)])

#Regional tables
regions=["All"]+sorted(P.region.unique())
rows=[]
for r in regions:
	m=np.ones(len(P),bool) if r=="All" else (P.region==r).values
	for l in range(NLEAD):
		base=dict(region=r,lead_month=l+1,target=str(targets[l]))
		rows.append(dict(base,quantity="shift",value=float(np.nanmean(shift[tmonth[l]-1][m]))))
		rows.append(dict(base,quantity="clim",value=float(np.nanmean(clim[tmonth[l]-1][m]))))
		rows.append(dict(base,quantity="clim_recent",value=float(np.nanmean(clim_recent[tmonth[l]-1][m]))))
		for j in range(NMEM):
			rows.append(dict(base,quantity="fc_anom",member=j,value=float(np.nanmean(fc_anom[l,m,j]))))
		for name in events:
			rows.append(dict(base,quantity="event_anom",event=name,value=float(np.nanmean(ev[name][l][m]))))
pd.DataFrame(rows).to_csv(OUT + "monthly.csv",index=False)
px=[]
for l in range(NLEAD):
	px.append(pd.DataFrame(dict(coord_id=cid,region=P.region,lead_month=l+1,target=str(targets[l]),shift=shift[tmonth[l]-1],
		clim=clim[tmonth[l]-1],fc_anom_median=np.nanmedian(fc_anom[l],axis=1),
		event_anom_mean=np.mean([ev[e][l] for e in events],axis=0))))
pd.concat(px).to_csv(OUT + "pixels.csv",index=False)
print("Saved monthly.csv, pixels.csv",flush=True)

#Interannual SD of monthly-mean SST: observed vs hindcast single members (same target years: init years 1985-2023)
V=xr.concat([xr.open_dataset(PIXEL_DIR + "hindcast_sst_var_part" + str(k) + ".nc") for k in range(1,9)],dim="coord_id").sel(coord_id=cid)
Ov=O.values
years=np.arange(1985,2025)
rows=[]
for im in range(1,13):
	for l in range(1,NLEAD+1):
		off=im-1+l-1
		tmo=off%12+1
		ty=np.arange(1985,2024)+off//12
		obs=Ov[np.searchsorted(years,ty),tmo-1]
		sd_obs=np.nanstd(obs,axis=0,ddof=1)
		sd_mod=V.sd_member.sel(init_month=im,lead_month=l).values
		ratio=sd_mod/sd_obs
		for r in regions:
			m=np.ones(len(P),bool) if r=="All" else (P.region==r).values
			rows.append(dict(region=r,init_month=im,lead_month=l,target_month=tmo,sd_obs=float(np.nanmedian(sd_obs[m])),
				sd_model=float(np.nanmedian(sd_mod[m])),ratio=float(np.nanmedian(ratio[m])),
				ratio_p25=float(np.nanquantile(ratio[m],0.25)),ratio_p75=float(np.nanquantile(ratio[m],0.75))))
pd.DataFrame(rows).to_csv(OUT + "sd.csv",index=False)
print("Saved sd.csv")
