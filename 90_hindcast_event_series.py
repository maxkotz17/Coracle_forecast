import sys
import numpy as np
import pandas as pd
import xarray as xr
import pyarrow.dataset as ds
from coracle_utils import *
from impact import Impact

#Regional time series of past El Nino events in the hindcasts and observations (user 2026-11-05; input of 91): for every
#initialisation from May of the onset year to the end of the event's verification window (CLAUDE.md: El Nino windows
#+6 months; 2015 -> 2015-05 .. 2016-11, 2023 -> 2023-05 .. 2024-10) and lead month 1-7, the % of forecast locations
#(73,064 cells of 22 in the forecast coral reef provinces, as 19) exposed to DHW >= 4 / 8 and heat-driven bleaching
#>= 10 / 30%, with the rules of the forecast products (19): "k" (DHW: fraction of members >= k of 79 allyears per
#province, threshold and lead; bleaching: fraction of 1000 realisations (member cycle x impact-parameter draw, rng 42 as 19,
#full fit of <spec>) >= k of 41 allyears, tuned at 10%) and "p50" (>= 0.5). Hindcast members 0-24 (the members the k were
#tuned on; 2023 inits have 51). Note: the k and the impact models are fitted on all years, including the event (as the
#forecast product). Observed: the same for observed CoralTemp DHW (22; bleaching with the lead-0 k), per target month.
#Output: OUT_DIR/hindcast_event_<year>_<spec>.csv (kind = hindcast | observed, init, lead_month, month, region, variable,
#threshold, rule (k | p50), pct, nlocations); copy to data/. Usage: python 90_hindcast_event_series.py <onset year> [spec]
#(HPC, 8 CPUs for memory, ~20 min)
#2026-12-06 (user, as 19): locations = forecast cells with Coral/Algae; rule k = k tuned at each threshold (no nested kn); bleaching >= 30% without the NW Pacific
#(no rows), Global = % of the reef area of all five provinces.
#Weights (user 2026-11-26): pct = % of coral reef area (Allen Coral Atlas Coral/Algae, coracle_utils.reef_weights), as 19; nlocations = count.

YEAR=int(sys.argv[1])
SPEC=sys.argv[2] if len(sys.argv)>2 else "v2_mixed"
END={2015:"2016-11",2023:"2024-10",1997:"1998-11",2009:"2010-10"}[YEAR]
inits=pd.period_range(str(YEAR) + "-05",END,freq="M")
N_REAL=1000
NMEM=25
ids=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").coord_id for p in range(1,9)],dim="coord_id").values
region_all=pd.read_csv("data/pixel_map.csv").set_index("coord_id").region.reindex(ids).values
sel=forecast_cells(ids,region_all)
ids,region=ids[sel],region_all[sel]
w=reef_weights(ids)
print(len(ids),"locations in the forecast provinces",flush=True)
IM=Impact(SPEC)
models=IM.model_of(ids)
hasm=models!="None"
eps=IM.draws(N_REAL,np.random.default_rng(42))
member_idx=np.arange(N_REAL)%NMEM
KD=pd.read_csv("model_outputs/dhw_k_regional_allyears.csv").set_index(["threshold","group","lead"]).k
KB=pd.read_csv("model_outputs/" + SPEC + "/bleaching_agreement_k_regional_allyears.csv").set_index(["group","lead"]).k
KB30=pd.read_csv("model_outputs/" + SPEC + "/t30/bleaching_agreement_k_regional_allyears.csv").set_index(["group","lead"]).k
def kd(t,l):
	return pd.Series(region).map(KD.xs((t,l),level=["threshold","lead"])).values.astype(float)
def kb(l,K=KB):
	return pd.Series(models).map(K.xs(l,level="lead")).values.astype(float)
regions=["Global"]+FORECAST_PROVINCES
rows=[]
def add(kind,init,l,month,var,t,rule,yes,valid):
	yes=yes&np.isin(region,provinces_for(var,t))
	for r in regions:
		if r!="Global" and r not in provinces_for(var,t):
			continue
		s=valid&(np.ones(len(ids),bool) if r=="Global" else region==r)
		rows.append(dict(kind=kind,init=init,lead_month=l,month=month,region=r,variable=var,threshold=t,rule=rule,
			pct=100*yes[s]@w[s]/w[s].sum(),nlocations=int(s.sum()),area_km2=w[s].sum()))
def bleach_frac(D,thr):
	"""Fraction of realisations with heat-driven bleaching >= thr; D: (n, N_REAL) DHW, processed in chunks."""
	out={t:np.zeros(len(D)) for t in thr}
	for a in range(0,len(D),5000):
		B=np.clip(IM.bleach(D[a:a+5000],models[a:a+5000],eps=eps),0,100)
		for t in thr:
			out[t][a:a+5000]=(B>=t).mean(1)
	return out
def products(kind,init,l,month,frac_d,frac_b,lk):
	for t in (4,8):
		ok=np.isfinite(frac_d[t])
		add(kind,init,l,month,"DHW",t,"p50",ok&(frac_d[t]>=0.5),np.ones(len(ids),bool))
		yes=ok&(frac_d[t]>=(kd(t,lk) if kind=="hindcast" else 0.5))
		add(kind,init,l,month,"DHW",t,"k",yes,np.ones(len(ids),bool))
	for t in (10,30):
		add(kind,init,l,month,"Bleaching",t,"p50",hasm&(frac_b[t]>=0.5),hasm)
		add(kind,init,l,month,"Bleaching",t,"k",hasm&(frac_b[t]>=kb(lk,KB if t==10 else KB30)),hasm)

#### Hindcasts ####
for init in inits:
	F=ds.dataset(FORECAST_DIR + "dhw/initialization=" + init.strftime("%Y-%m")).to_table(
		columns=["coord_id","member","lead_month","dhw"],filter=ds.field("member")<=NMEM-1).to_pandas()
	cols=np.searchsorted(ids,F.coord_id.values)
	keep=cols<len(ids)
	keep[keep]=ids[cols[keep]]==F.coord_id.values[keep]
	A=np.full((NMEM,7,len(ids)),np.nan,dtype=np.float32)
	A[F.member.values[keep],F.lead_month.values[keep]-1,cols[keep]]=F.dhw.values[keep]
	del F
	for l in range(1,8):
		X=A[:,l-1,:].T
		miss=~np.isfinite(X).all(1)
		frac_d={t:np.where(miss,np.nan,(X>=t).mean(1)) for t in (4,8)}
		frac_b=bleach_frac(np.nan_to_num(X[:,member_idx]),(10,30))
		frac_b={t:np.where(miss,0,v) for t,v in frac_b.items()}
		products("hindcast",str(init),l,str(init+(l-1)),frac_d,frac_b,l)
	print(init,"done; cells with missing members:",int(miss.sum()),flush=True)

#### Observations (target months of the axis) ####
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs.sel(
	month=slice(str(inits[0]),END)).load() for p in range(1,9)],dim="coord_id").sel(coord_id=ids)
for m in O.month.values:
	d=O.sel(month=m).values.astype(float)
	ok=np.isfinite(d)
	frac_d={t:np.where(ok,(d>=t).astype(float),np.nan) for t in (4,8)}
	frac_b=bleach_frac(np.broadcast_to(np.nan_to_num(d)[:,None],(len(d),N_REAL)),(10,30))
	frac_b={t:np.where(ok,v,0) for t,v in frac_b.items()}
	products("observed","",0,str(pd.Period(pd.Timestamp(m),"M")),frac_d,frac_b,0)
fn=OUT_DIR + "hindcast_event_" + str(YEAR) + "_" + SPEC + ".csv"
pd.DataFrame(rows).to_csv(fn,index=False)
print("Saved",fn,len(rows))
