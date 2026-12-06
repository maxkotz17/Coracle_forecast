import numpy as np
import pandas as pd
import xarray as xr
import sys
from coracle_utils import *

#Exceedance curves for all forecast locations (as Coracle Extended Data Fig. 6): % of locations whose
#peak DHW / heat-driven bleaching over a window of lead months exceeds each level, for the forecast
#(DHW: per ensemble member; bleaching: per realisation with its impact-coefficient draw) and the
#counterfactual forecast (per realisation). Counts are summed over parts within each member or
#realisation before quantiles are taken. Global impact model, coefficient draws as 19.
#Usage: python 20_exceedance_curves.py <tag> [first lead, default 2] [last lead, default 7] [spec]
#spec (v2_mixed / v2_linear): bleaching of the impact models of 53 via impact.py, parameter draws as 19 <tag> <spec>;
#output with suffix _<spec>. Regions = coral reef provinces (70); bleaching curves only over locations with a bleaching model
#(no-model regions: DHW curves only).
#Locations (user 2026-12-06): forecast cells with Coral/Algae (coracle_utils.forecast_cells), all five provinces at every level.
#Weights (user 2026-11-26): % of coral reef area (Allen Coral Atlas Coral/Algae, coracle_utils.reef_weights), as 19.

tag=sys.argv[1]
SPEC=next((a for a in sys.argv[2:] if a in ("v2_mixed","v2_linear")),None)
SUF="" if SPEC is None else "_" + SPEC
nums=[int(a) for a in sys.argv[2:] if a.isdigit()]
l0=nums[0] if len(nums)>0 else 2
l1=nums[1] if len(nums)>1 else 7
region_of=pd.read_csv("data/pixel_map.csv").set_index("coord_id").region
regions=["Global"]+FORECAST_PROVINCES     #user 2026-11-03: forecast provinces only (coracle_utils)
#v2 sigmoid models reach up to ~70% bleaching
levels={"DHW":np.arange(0,30.01,0.5),"Bleaching":np.arange(0,(100 if SPEC else 60)+0.01,1.0)}

rng=np.random.default_rng(42)
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index]
g=rng.multivariate_normal(coefs.values,vcov.values,size=N_REAL)
if SPEC:
	from impact import Impact
	IM=Impact(SPEC)
	eps=IM.draws(N_REAL,np.random.default_rng(42))

counts={}
nloc={}
ncount={}
for p in range(1,9):
	D=xr.open_dataset(OUT_DIR + "DHW_pixels" + str(p) + "_" + tag + ".nc").sel(lead_month=slice(l0,l1))
	#Region from the current location table (regions may be redefined after 05 ran); forecast provinces only (user 2026-11-03)
	#loaded first: fancy indexing of the lazily opened file re-reads it on every access (GPFS, very slow)
	D=D.load().isel(Site_ID=np.flatnonzero(forecast_cells(D.Site_ID.values,region_of.loc[D.Site_ID.values].values)))
	region=region_of.loc[D.Site_ID.values].values
	w=reef_weights(D.Site_ID.values)
	slope=g[:,[0]]+g[:,[1]]*D.abs_lat.values[np.newaxis,:]
	f_mem=D.DHW_fact.max("lead_month").values
	f_real=f_mem[D.member_idx.values]
	c_real=D.DHW_cf.max("lead_month").values
	if SPEC:
		#Peak bleaching = f(peak DHW): f is increasing in DHW for every model (with the parameter draw of the realisation)
		models=IM.model_of(D.Site_ID.values)
		B_f=np.clip(IM.bleach(f_real.T,models,eps=eps).T,0,100)
		B_c=np.clip(IM.bleach(c_real.T,models,eps=eps).T,0,100)
	else:
		B_f=np.clip(slope*f_real,0,None)
		B_c=np.clip(slope*c_real,0,None)
	fields={("DHW","fact"):f_mem,("DHW","cf"):c_real,("Bleaching","fact"):B_f,("Bleaching","cf"):B_c}
	has=np.array([m!="None" for m in models]) if SPEC else np.ones(len(region),bool)
	for reg in regions:
		rsel=np.ones(len(region),bool) if reg=="Global" else region==reg
		for (var,scen),v in fields.items():
			sel=rsel&has if var=="Bleaching" else rsel
			nloc[(reg,var)]=nloc.get((reg,var),0)+(w[sel].sum() if scen=="fact" else 0)
			ncount[(reg,var)]=ncount.get((reg,var),0)+(int(sel.sum()) if scen=="fact" else 0)
			vs=v[:,sel]
			c=np.stack([(vs>x)@w[sel] for x in levels[var]],axis=1)
			counts[(reg,var,scen)]=counts.get((reg,var,scen),0)+c
	print("Part " + str(p) + " done")

rows=[]
for (reg,var,scen),c in counts.items():
	if nloc[(reg,var)]==0:
		continue
	pct=100*c/nloc[(reg,var)]
	q=np.quantile(pct,[0.025,0.5,0.975,0.99],axis=0)
	for k,x in enumerate(levels[var]):
		rows.append(dict(region=reg,nlocations=ncount[(reg,var)],area_km2=nloc[(reg,var)],variable=var,scenario=scen,level=x,
			p025=q[0,k],median=q[1,k],p975=q[2,k],p99=q[3,k]))
pd.DataFrame(rows).to_csv(OUT_DIR + "exceedance_curves_pixels_" + tag + "_leads" + str(l0) + "-" + str(l1) + SUF + ".csv",index=False)
print("Saved exceedance curves")
