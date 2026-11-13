import numpy as np
import pandas as pd
import xarray as xr
import sys
from coracle_utils import *
from impact import Impact

#Counterfactual uncertainty from the GMT-slopes alone (user 2026-11-13, for the time series of 93 ts): the counterfactual
#realisations of 05 pair one member with one of the 100 block-bootstrap slope samples (sample_idx, each used 10x). Per region,
#the slope samples are ranked by the attributable DHW they remove (mean over the region's locations and lead months 2-7 of
#DHW_fact[member] - DHW_cf), and the forecast rule of 19 (nested k "kn" for bleaching >= 30%, k for 10% and DHW) is applied to the
#counterfactual realisations of the 10 samples removing the least ("low": ~5th percentile of the slope uncertainty, highest
#counterfactual) and the most ("high": ~95th, lowest counterfactual), each 100 realisations covering all members; "all" = all
#1000 realisations (reproduces 19's cf series). Same impact-parameter draws as 19 (rng 42).
#Usage: python 99_cf_slope_band.py <tag> [spec, default v2_mixed] -> OUT_DIR/cf_slope_band_<tag>_<spec>.csv (copy to data/);
#8 CPUs, ~20 min (two passes over the 8 parts)

tag=sys.argv[1]
SPEC=next((a for a in sys.argv[2:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
NS=10
l0,l1=2,7
region_of=pd.read_csv("data/pixel_map.csv").set_index("coord_id").region
regions=["Global"]+FORECAST_PROVINCES
IM=Impact(SPEC)
eps=IM.draws(N_REAL,np.random.default_rng(42))
KREG=pd.read_csv("model_outputs/" + SPEC + "/bleaching_agreement_k_regional_allyears.csv").set_index(["group","lead"]).k
KN=pd.read_csv("model_outputs/" + SPEC + "/t30/bleaching_agreement_k_regional_allyears.csv").set_index(["group","lead"]).k
KD=pd.read_csv("model_outputs/dhw_k_regional_allyears.csv").set_index(["threshold","group","lead"]).k

def load(p):
	D=xr.open_dataset(OUT_DIR + "DHW_pixels" + str(p) + "_" + tag + ".nc").load()
	return D.isel(Site_ID=np.flatnonzero(np.isin(region_of.loc[D.Site_ID.values].values,FORECAST_PROVINCES)))
def rsel(region,reg):
	return np.ones(len(region),bool) if reg=="Global" else region==reg

#Pass 1: attributable DHW per region and slope sample
shift={}
for p in range(1,9):
	D=load(p)
	region=region_of.loc[D.Site_ID.values].values
	d=(D.DHW_fact.isel(member=D.member_idx)-D.DHW_cf).sel(lead_month=slice(l0,l1)).mean("lead_month").transpose("real","Site_ID").values
	for reg in regions:
		s=pd.Series(d[:,rsel(region,reg)].sum(1)).groupby(D.sample_idx.values).sum()
		shift[reg]=shift.get(reg,0)+s
	sample_idx=D.sample_idx.values
	months=pd.DatetimeIndex(D.month.values)
	print("Pass 1 part",p)
groups={}
for reg in regions:
	order=shift[reg].sort_values().index.values
	groups[reg]={"all":np.ones(N_REAL,bool),"low":np.isin(sample_idx,order[:NS]),"high":np.isin(sample_idx,order[-NS:])}

#Pass 2: rule-based counterfactual counts per group
counts={}
nloc={}
for p in range(1,9):
	D=load(p)
	region=region_of.loc[D.Site_ID.values].values
	models=IM.model_of(D.Site_ID.values)
	ok_b=models!="None"
	X=D.DHW_cf.transpose("real","lead_month","Site_ID").values
	B=np.empty(X.shape)
	for l in range(X.shape[1]):
		B[:,l,:]=IM.bleach(X[:,l,:].T,models,eps=eps).T
	B=np.clip(B,0,100)
	nlead=X.shape[1]
	def kmod(K,l):
		return pd.Series(models).map(K.xs(l,level="lead")).values.astype(float)
	for reg in regions:
		rs=rsel(region,reg)
		for gname,gm in groups[reg].items():
			pb10=(B[gm]>=10).mean(0)
			pb30=(B[gm]>=30).mean(0)
			pd4=(X[gm]>=4).mean(0)
			pd8=(X[gm]>=8).mean(0)
			for l in range(nlead):
				y10=(pb10[l]>=kmod(KREG,l+1))&ok_b
				y30=(pb30[l]>=kmod(KN,l+1))&ok_b&y10
				y4=pd4[l]>=pd.Series(region).map(KD.xs((4,l+1),level=["threshold","lead"])).values.astype(float)
				y8=pd8[l]>=pd.Series(region).map(KD.xs((8,l+1),level=["threshold","lead"])).values.astype(float)
				for (var,t),y,ok in [(("Bleaching",10),y10,ok_b),(("Bleaching",30),y30,ok_b),(("DHW",4),y4,True),(("DHW",8),y8,True)]:
					key=(reg,var,t,gname,l)
					counts[key]=counts.get(key,0)+int((y&rs).sum())
					if gname=="all":
						nloc[(reg,var,t,l)]=nloc.get((reg,var,t,l),0)+int((rs&ok).sum())
	print("Pass 2 part",p)
out=pd.DataFrame([dict(region=reg,variable=var,threshold=t,group=g,lead_month=l+1,month=months[l],nlocations=nloc[(reg,var,t,l)],
	pct=100*c/nloc[(reg,var,t,l)]) for (reg,var,t,g,l),c in counts.items()])
fn=OUT_DIR + "cf_slope_band_" + tag + "_" + SPEC + ".csv"
out.to_csv(fn,index=False)
print("Saved",fn)
