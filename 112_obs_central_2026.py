import sys
import glob
import importlib
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *
from impact import Impact
preinit=importlib.import_module("04_preinit_obs")

#Observed 2026 bleaching season, central estimate (user 2026-12-08, press report: Tropical Atlantic May-October 2026): % of reef area whose heat-driven bleaching reaches 10 / 30 / 50% at ANY time
#in the window, from observed CoralTemp DHW (scenario fact) and from DHW without current warming (cf = hotspot - central slope x dGMT, as 99 but the central regression slope of 18).
#rule "central" = central impact-model parameters and central slope (no tuned k, no realisations); for comparison "k" / "p50" = 99's rules, met in at least one month of the window
#(1000 realisations: parameter draw x slope sample).
#Output: OUT_DIR/obs_central_2026_<region>.csv; per reef location obs_likelihood_2026_<region>.csv = fraction of the 1000 realisations reaching bleaching >= 30% at any time in the window
#(P30_fact, P30_cf; press maps, 100_press_data.py) and k_fact / k_cf = the tuned-k rule met in at least one month (copy both to data/). Usage (HPC, 8 CPUs, ~5 min): python 112_obs_central_2026.py [region, default Caribbean] [first month] [last month]

args=sys.argv[1:]
REG=args[0] if args else "Caribbean"
A,B=(args[1:3] if len(args)>2 else ("2026-05","2026-10"))
SPEC="v2_mixed"
dGMT=pd.read_csv("data/dGMT.csv").set_index("end_year").loc[2025,"dGMT"]
IM=Impact(SPEC)
eps=IM.draws(N_REAL,np.random.default_rng(42))
KK={t:pd.read_csv("model_outputs/" + SPEC + s + "/bleaching_agreement_k_regional_allyears.csv").set_index(["group","lead"]).k[(REG,0)] for t,s in [(10,""),(30,"/t30")]}
region_of=pd.read_csv("data/location_regions.csv").set_index("coord_id").region
umonths=pd.period_range(A,B,freq="M")
dates=pd.date_range(umonths[0].start_time-pd.Timedelta(days=84),umonths[-1].end_time.normalize(),freq="D")
months=dates.to_period("M")
doy=np.minimum(dates.dayofyear.values,365)
def monthly_dhw(h):
	"""Daily hotspots (day, loc) -> monthly maximum DHW (month, loc), as 99."""
	c=np.concatenate((np.zeros((1,h.shape[1])),np.cumsum(np.where(h>1,h,0),axis=0)))
	d=np.full(h.shape,np.nan)
	d[83:]=(c[84:]-c[:-84])/7
	return np.stack([np.nanmax(d[months==m],axis=0) for m in umonths])
rows=[]
locs=[]
area=0
for part in range(1,9):
	S,_=load_slopes("pixels" + str(part))
	ids=S.Site_ID.values
	ids=ids[forecast_cells(ids,region_of.reindex(ids).values)&(region_of.reindex(ids).values==REG)]
	if len(ids)==0:
		continue
	S=S.sel(Site_ID=ids).transpose("sample","dayofyear","Site_ID").values
	c=xr.open_dataarray(load_locations("pixels" + str(part))[2]).load()
	c=c.rename(coord_id="Site_ID") if "coord_id" in c.dims else c
	c=c.sel(Site_ID=ids).transpose("dayofyear","Site_ID").values
	H=np.nan_to_num(np.stack([xr.open_dataarray(preinit.day_file(d,"pixels")).load().sel(Site_ID=ids).values for d in dates]).astype(float))
	w=reef_weights(ids)
	models=np.full(len(ids),REG)
	F=monthly_dhw(H)
	loc=pd.DataFrame({"coord_id":ids})
	_,sample_idx=realisation_map(1,S.shape[0])
	Cs=np.stack([monthly_dhw(H-S[s][doy-1]*dGMT) for s in range(S.shape[0])])
	for scen,cen in [("fact",F),("cf",monthly_dhw(H-c[doy-1]*dGMT))]:
		b=np.clip(IM.bleach(cen.max(0),models),0,100)
		for t in [10,30,50]:
			rows.append((scen,"central",t,w@(b>=t)))
		rows.append((scen,"mean_bleaching","",w@b))
		rows.append((scen,"mean_peak_dhw","",w@cen.max(0)))
		p=[]
		hit=np.zeros((len(ids),N_REAL),bool)
		for mi in range(len(umonths)):
			X=np.broadcast_to(F[mi][:,None],(len(ids),N_REAL)) if scen=="fact" else Cs[sample_idx,mi,:].T
			Bm=np.clip(IM.bleach(X,models,eps=eps),0,100)
			hit|=Bm>=30
			p.append([(Bm>=t).mean(1) for t in (10,30)])
		p=np.array(p).max(0)
		loc["P30_" + scen]=hit.mean(1)
		loc["k_" + scen]=p[1]>=KK[30]
		for i,t in enumerate((10,30)):
			rows.append((scen,"k",t,w@(p[i]>=KK[t])))
			rows.append((scen,"p50",t,w@(p[i]>=0.5)))
	locs.append(loc)
	area+=w.sum()
	print("Part",part,len(ids),"locations",flush=True)
T=pd.DataFrame(rows,columns=["scenario","rule","threshold","value"]).groupby(["rule","threshold","scenario"]).value.sum().reset_index()
T["value"]/=area
T.loc[T.rule.isin(["central","k","p50"]),"value"]*=100
T.insert(0,"region",REG)
pd.concat(locs).to_csv(OUT_DIR + "obs_likelihood_2026_" + REG + ".csv",index=False)
T["window"]=A + "/" + B
T.to_csv(OUT_DIR + "obs_central_2026_" + REG + ".csv",index=False)
print(T.round(2).to_string())
