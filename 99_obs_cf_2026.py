import numpy as np
import pandas as pd
import xarray as xr
import importlib
import sys
from coracle_utils import *
from impact import Impact
preinit=importlib.import_module("04_preinit_obs")

#Observed and counterfactual observed extent of heat-driven bleaching in 2026 so far (user 2026-11-14, press figure 100):
#observed daily CoralTemp hotspots (04's per-day store) at all forecast-province locations, and the counterfactual = hotspot -
#slope(dayofyear, location) * dGMT for each of the 100 bootstrap slope samples (18, as 05). Monthly maximum DHW (complete months,
#May 2026 onwards), heat-driven bleaching through the province impact models (impact.py, 1000 parameter draws, rng 42 as 19/89;
#counterfactual realisation r = slope sample sample_idx[r] of realisation_map(1, 100) x parameter draw r). Rules as 89 on observed
#DHW (lead-0 k of 41 allyears, tuned at each threshold; user 2026-12-06, no nested kn) and p50; DHW >= 4 / 8 (k rule for DHW = threshold
#on the single observed value). Factual rows reproduce 89's observed 2026 series.
#Usage: python 99_obs_cf_2026.py [spec, default v2_mixed] [dGMT end year, default 2025] -> OUT_DIR/obs_cf_2026_<spec>.csv (copy to data/)
#8 CPUs, ~15 min
#Locations (user 2026-12-06, as 19): forecast cells with Coral/Algae; bleaching >= 30% without the NW Pacific, Global = % of the reef area of all five provinces.
#Weights (user 2026-11-26): pct = % of coral reef area (Allen Coral Atlas Coral/Algae, coracle_utils.reef_weights), as 19; nlocations = count.

SPEC=next((a for a in sys.argv[1:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
endyr=next((int(a) for a in sys.argv[1:] if a.isdigit()),2025)
dGMT=pd.read_csv("data/dGMT.csv").set_index("end_year").loc[endyr,"dGMT"]
START=pd.Timestamp("2026-05-01")
IM=Impact(SPEC)
eps=IM.draws(N_REAL,np.random.default_rng(42))
K10=pd.read_csv("model_outputs/" + SPEC + "/bleaching_agreement_k_regional_allyears.csv").set_index(["group","lead"]).k.xs(0,level="lead")
K30=pd.read_csv("model_outputs/" + SPEC + "/t30/bleaching_agreement_k_regional_allyears.csv").set_index(["group","lead"]).k.xs(0,level="lead")
region_of=pd.read_csv("data/location_regions.csv").set_index("coord_id").region
regions=["Global"]+FORECAST_PROVINCES

import glob
avail=sorted(glob.glob(PIXEL_DIR + "obs_hotspot/hs_pixels_*.nc"))
last=pd.Timestamp(avail[-1][-11:-3])
dates=pd.date_range(START-pd.Timedelta(days=84),last,freq="D")
months=dates.to_period("M")
umonths=[m for m in months.unique() if m.start_time>=START and m.end_time.normalize()<=last]
print("Days",dates[0].date(),"-",last.date(),"; months",[str(m) for m in umonths])
doy=np.minimum(dates.dayofyear.values,365)

def daily_dhw(h):
	"""h (..., day, loc) -> DHW (..., day, loc), NaN for the first 83 days."""
	c=np.cumsum(np.where(h>1,h,0),axis=-2)
	c=np.concatenate((np.zeros_like(c[...,:1,:]),c),axis=-2)
	out=np.full(h.shape,np.nan,dtype=np.float32)
	out[...,83:,:]=(c[...,84:,:]-c[...,:-84,:])/7
	return out
def monthly(d):
	return np.stack([np.nanmax(d[...,months==m,:],axis=-2) for m in umonths],axis=-2)

counts={}
nloc={}
ncount={}
for part in range(1,9):
	S,_=load_slopes("pixels" + str(part))
	ids=S.Site_ID.values
	keep=forecast_cells(ids,region_of.reindex(ids).values)
	ids=ids[keep]
	S=S.sel(Site_ID=ids).transpose("sample","dayofyear","Site_ID").values
	region=region_of.loc[ids].values
	w=reef_weights(ids)
	models=IM.model_of(ids)
	hasm=models!="None"
	H=np.stack([xr.open_dataarray(preinit.day_file(d,"pixels")).load().sel(Site_ID=ids).values for d in dates])
	H=np.nan_to_num(H.astype(np.float32))
	F=monthly(daily_dhw(H))                                             #(month, loc)
	_,sample_idx=realisation_map(1,S.shape[0])
	C=np.stack([monthly(daily_dhw(H-S[s][doy-1]*dGMT)) for s in range(S.shape[0])])    #(sample, month, loc)
	k10=pd.Series(models).map(K10).values.astype(float)
	k30=pd.Series(models).map(K30).values.astype(float)
	for mi,m in enumerate(umonths):
		for scen,X in [("fact",np.broadcast_to(F[mi][:,None],(len(ids),N_REAL))),("cf",C[sample_idx,mi,:].T)]:
			ok=np.isfinite(X).all(1)
			B=np.clip(IM.bleach(np.nan_to_num(X),models,eps=eps),0,100)
			p10=(B>=10).mean(1)
			p30=(B>=30).mean(1)
			pd4=(X>=4).mean(1)
			pd8=(X>=8).mean(1)
			yes={("Bleaching",10,"k"):p10>=k10,("Bleaching",10,"p50"):p10>=0.5,("Bleaching",30,"k"):p30>=k30,("Bleaching",30,"p50"):p30>=0.5,
				("DHW",4,"k"):pd4>=0.5,("DHW",4,"p50"):pd4>=0.5,("DHW",8,"k"):pd8>=0.5,("DHW",8,"p50"):pd8>=0.5}
			for (var,t,rule),y in yes.items():
				valid=ok&(hasm if var=="Bleaching" else True)
				y=y&np.isin(region,provinces_for(var,t))
				for reg in regions:
					if reg!="Global" and reg not in provinces_for(var,t):
						continue
					s=valid&(True if reg=="Global" else region==reg)
					key=(reg,var,t,rule,scen,m)
					counts[key]=counts.get(key,0)+(y&s)@w
					nloc[key]=nloc.get(key,0)+s@w
					ncount[key]=ncount.get(key,0)+int(s.sum())
	print("Part",part,"done:",len(ids),"locations")
out=pd.DataFrame([dict(region=k[0],variable=k[1],threshold=k[2],rule=k[3],scenario=k[4],month=k[5].start_time,nlocations=ncount[k],area_km2=nloc[k],
	pct=100*c/nloc[k]) for k,c in counts.items()])
fn=OUT_DIR + "obs_cf_2026_" + SPEC + ".csv"
out.to_csv(fn,index=False)
print(out[(out.variable=="Bleaching")&(out.threshold==30)&(out.rule=="k")].pivot_table(index=["region","month"],columns="scenario",values="pct").round(1))
print("Saved",fn)
