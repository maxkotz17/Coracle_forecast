import numpy as np
import pandas as pd
import xarray as xr
import sys
from coracle_utils import *

#Combine the per-part forecast DHW files for all forecast locations (05 with locset pixels1-8) into:
# - per-location metrics (as 06 + 08 + 11 + 13): peak month/DHW of the ensemble-median curve, peak
#   heat-driven bleaching, attributable peak DHW and bleaching, exceedance probabilities, exposure
#   and fraction of attributable forecast risk (FAFR) for DHW>=4/8 and bleaching>=10/20%
# - regional time series of the % of locations exceeding each threshold, forecast and counterfactual,
#   from counts summed over parts within each member/realisation before taking quantiles
# - summary table and FAFR curves over a window of lead months (as 13)
#Bleaching: global impact model, one coefficient draw per realisation (same draws for all parts),
#zero-DHW baseline. Usage: python 19_pixels_aggregate.py <tag> [first lead, default 2] [last lead, default 7] [spec]
#spec (v2_mixed / v2_linear, PLAN_aerial_baseline.md Stage 4): impact models of 53 via impact.py instead (regional model
#per location from its coral reef province, f(DHW) - f(0) clipped to 0-100, central full-fit parameters + one covariance draw
#per realisation); outputs with suffix _<spec>. Bleaching thresholds 10% and 30% (user 2026-10-30; severe 40% -> 30% on 2026-11-05, as Hughes et al.); since 2026-11-03 both as %
#of ALL locations with a bleaching model (every province except the Tropical Eastern Pacific: NaN), so the 10% and 30% series
#share one denominator and are nested.
#Regions = coral reef provinces (70, data/pixel_map.csv).
#Weights (user 2026-11-26, as the Coracle attribution): every % (regional time series, summary table, FAFR curves) is a % of
#coral reef area, each location weighted by its Allen Coral Atlas Coral/Algae area (coracle_utils.reef_weights; FORECAST_WEIGHT=cells
#for location counts); nlocations = number of locations, area_km2 = their summed weight; pixel_metrics column weight.
#Bleaching exposure (spec runs; user 2026-10-30, as the validated yes/no product): a location is exposed if at any lead month
#l of the window the fraction of realisations with bleaching >= threshold reaches k(region, l), the k tuned per impact
#region and lead to frequency bias 1 over all hindcast years (41 <spec> [t30]: bleaching_agreement_k_regional_allyears.csv,
#copied to model_outputs/<spec>/[t30/] on the HPC); counterfactual with the same k. The 50% rule on the window maximum is
#kept as exposed_*_50. FAFR (1 - P_cf / P_f of the window maximum) is unchanged.
#Two forecast products (user 2026-10-30, DHW k added 2026-11-02): "p50" = a location counts where >= 50% of members (DHW
#forecast) / realisations (bleaching, counterfactual) reach the threshold (conservative, fewer false positives); "k" = where
#the fraction reaches the tuned k (frequency bias 1, i.e. the expected extent): bleaching k of 41, DHW k of 79 (per region,
#threshold and lead on all hindcast years: model_outputs/dhw_k_regional_allyears.csv; range: its LOYO folds), the same k
#for the counterfactual. Per-location exposure: exposed_* = k rule, exposed_*_50 = 50% rule (DHW and bleaching).
#Regional time series (column rule): "p50" and "k" per lead month (k: p05 / p95 = with the largest / smallest k of the
#leave-one-year-out folds, bleaching_agreement_k_regional.csv), and "realisations" (median and 5-95% range over members /
#realisations of the % of locations reaching the threshold). Summary table and FAFR curves (window l0-l1): rule "k" and
#"p50".

tag=sys.argv[1]
SPEC=next((a for a in sys.argv[2:] if a in ("v2_mixed","v2_linear")),None)
SUF="" if SPEC is None else "_" + SPEC
nums=[int(a) for a in sys.argv[2:] if a.isdigit()]
l0=nums[0] if len(nums)>0 else 2
l1=nums[1] if len(nums)>1 else 7
parts=range(1,9)
region_of=pd.read_csv("data/pixel_map.csv").set_index("coord_id").region
regions=["Global"]+FORECAST_PROVINCES     #user 2026-11-03: forecast provinces only (coracle_utils)
thresholds=[("DHW",4),("DHW",8),("Bleaching",10),("Bleaching",30 if SPEC else 20)]

#Global impact model coefficient draws, one per realisation
rng=np.random.default_rng(42)
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index]
g=rng.multivariate_normal(coefs.values,vcov.values,size=N_REAL)
if SPEC:
	from impact import Impact
	IM=Impact(SPEC)
	eps=IM.draws(N_REAL,np.random.default_rng(42))
	#k tuned at 10% for every bleaching threshold (user 2026-11-03: consistent, nested 10% / 30% products); denominators =
	#all locations with a bleaching model for every threshold (exposure impossible where the model cannot reach it)
	KREG={t:pd.read_csv("model_outputs/" + SPEC + "/bleaching_agreement_k_regional_allyears.csv")
		.set_index(["group","lead"]).k for v,t in thresholds if v=="Bleaching"}
	print("Tuned k per region and lead (forecast rule):",{t:K.unstack().to_dict("index") for t,K in KREG.items()})
	KL={t:pd.read_csv("model_outputs/" + SPEC + "/bleaching_agreement_k_regional.csv")
		.groupby(["group","lead"]).k for v,t in thresholds if v=="Bleaching"}
	#Nested k (rule "kn", user 2026-11-05, third product for comparison): bleaching >= 30% with the k tuned at 30% (41 <spec> t30
	#allyears, copied to model_outputs/<spec>/t30/ on the HPC) AND exposed at 10% (k tuned at 10%), so the 30% share never exceeds
	#the 10% share; at 10% (and for DHW) identical to k
	KN={t:pd.read_csv("model_outputs/" + SPEC + "/t" + str(t) + "/bleaching_agreement_k_regional_allyears.csv").set_index(["group","lead"]).k
		for v,t in thresholds if v=="Bleaching" and t!=10}
	KMIN={t:g.min() for t,g in KL.items()}
	KMAX={t:g.max() for t,g in KL.items()}
	KD=pd.read_csv("model_outputs/dhw_k_regional_allyears.csv").set_index(["threshold","group","lead"]).k
	KDL=pd.read_csv("model_outputs/dhw_k_regional.csv").groupby(["threshold","group","lead"]).k
	KDMIN,KDMAX=KDL.min(),KDL.max()
	def kmap(K,t,keys,l):
		"""k per location (keys: region of each location) for threshold t and lead l; DHW k series indexed (threshold, group, lead)."""
		return pd.Series(keys).map(K.xs((t,l),level=["threshold","lead"])).values.astype(float)
	def bleach_field(X,models):
		"""Heat-driven bleaching (real, lead_month, Site_ID) from DHW, realisation j with parameter draw j."""
		X=X.transpose("real","lead_month","Site_ID")
		v=X.values
		out=np.empty(v.shape)
		for l in range(v.shape[1]):
			out[:,l,:]=IM.bleach(v[:,l,:].T,models,eps=eps).T
		return xr.DataArray(np.clip(out,0,100),dims=X.dims,coords=X.coords)

rows=[]
counts={}
rcounts={}
nloc={}
ncount={}
for p in parts:
	D=xr.open_dataset(OUT_DIR + "DHW_pixels" + str(p) + "_" + tag + ".nc")
	if p==1:
		attrs=D.attrs
		months=pd.DatetimeIndex(D.month.values)
		nlead=D.sizes["lead_month"]
	#Region from the current location table (regions may be redefined after 05 ran); forecast provinces only (user 2026-11-03)
	#loaded first: fancy indexing of the lazily opened file re-reads it on every access (GPFS, very slow)
	D=D.load().isel(Site_ID=np.flatnonzero(np.isin(region_of.loc[D.Site_ID.values].values,FORECAST_PROVINCES)))
	region=region_of.loc[D.Site_ID.values].values
	w=reef_weights(D.Site_ID.values)
	slope=xr.DataArray(g[:,[0]]+g[:,[1]]*D.abs_lat.values[np.newaxis,:],dims=("real","Site_ID"))
	f_mem=D.DHW_fact
	f_real=D.DHW_fact.isel(member=D.member_idx)
	c_real=D.DHW_cf
	if SPEC:
		models=IM.model_of(D.Site_ID.values)
		B_f=bleach_field(f_real,models)
		B_c=bleach_field(c_real,models)
	else:
		B_f=(slope*f_real).clip(min=0)
		B_c=(slope*c_real).clip(min=0)
	fields={("DHW","fact"):f_mem,("DHW","cf"):c_real,("Bleaching","fact"):B_f,("Bleaching","cf"):B_c}
	#Locations where a threshold is evaluated (bleaching: a model reaching it)
	valid={(var,t):(models!="None") if (SPEC and var=="Bleaching") else np.ones(len(region),bool) for var,t in thresholds}

	#Per-location metrics: whole forecast for maps, window l0-l1 for exposure/FAFR
	med=f_mem.median("member")
	peak=med.max("lead_month")
	peak_lead=med.argmax("lead_month")+1
	win=dict(lead_month=slice(l0,l1))
	out=pd.DataFrame({"coord_id":D.Site_ID.values,"region":region,"lat":D.lat.values,"lon":D.lon.values,"weight":w,
		"peak_DHW":peak.values,"peak_lead_month":np.where(peak.values>0,peak_lead.values,0),
		"peak_bleach":np.clip(IM.bleach(peak.values,models) if SPEC else (coefs["DHW"]+coefs["DHW:abs_lat"]*D.abs_lat.values)*peak.values,0,100)})
	dDHW=f_real.max("lead_month")-c_real.max("lead_month")
	dB=(B_f-B_c).max("lead_month")
	out["dDHW_median"]=dDHW.median("real").values
	out["dDHW_p05"]=dDHW.quantile(0.05,"real").values
	out["dBleach_median"]=dB.median("real").values
	out["dBleach_p05"]=dB.quantile(0.05,"real").values
	for var,t in thresholds:
		fdim="member" if var=="DHW" else "real"
		p_f=(fields[(var,"fact")].sel(**win).max("lead_month")>=t).mean(fdim).values
		p_c=(fields[(var,"cf")].sel(**win).max("lead_month")>=t).mean("real").values
		k=var + str(t)
		ok=valid[(var,t)]
		p_f=np.where(ok,p_f,np.nan)
		p_c=np.where(ok,p_c,np.nan)
		out["valid_" + k]=ok
		out["P_" + k + "_fact"]=p_f
		out["P_" + k + "_cf"]=p_c
		out["exposed_" + k + "_fact"]=p_f>=0.5
		out["exposed_" + k + "_cf"]=p_c>=0.5
		if SPEC:
			#tuned-k rule per lead month (see header)
			out["exposed_" + k + "_fact_50"]=p_f>=0.5
			out["exposed_" + k + "_cf_50"]=p_c>=0.5
			ef=np.zeros(len(region),bool)
			ec=np.zeros(len(region),bool)
			for l in range(l0,l1+1):
				kl=pd.Series(models).map(KREG[t].xs(l,level="lead")).values.astype(float) if var=="Bleaching" else kmap(KD,t,region,l)
				ef|=ok&((fields[(var,"fact")].sel(lead_month=l)>=t).mean(fdim).values>=kl)
				ec|=ok&((fields[(var,"cf")].sel(lead_month=l)>=t).mean("real").values>=kl)
			out["exposed_" + k + "_fact"]=ef
			out["exposed_" + k + "_cf"]=ec
		with np.errstate(divide="ignore",invalid="ignore"):
			out["FAFR_" + k]=np.where(p_f>=0.1,1-p_c/p_f,np.nan)
	rows.append(out)

	#Regional exceedance counts per member/realisation and month
	for reg in regions:
		rsel=np.ones(len(region),bool) if reg=="Global" else region==reg
		for var,t in thresholds:
			sel=rsel&valid[(var,t)]
			nloc[(reg,var,t)]=nloc.get((reg,var,t),0)+w[sel].sum()
			ncount[(reg,var,t)]=ncount.get((reg,var,t),0)+int(sel.sum())
			ws=xr.DataArray(w[sel],dims="Site_ID")
			for scen in ["fact","cf"]:
				c=((fields[(var,scen)].isel(Site_ID=sel)>=t)*ws).sum("Site_ID").transpose(...,"lead_month").values
				key=(reg,var,t,scen)
				counts[key]=counts.get(key,0)+c
	#Rule-based regional counts per lead month: locations where the fraction of members / realisations reaching the
	#threshold is >= 0.5 (p50) or >= the tuned k (k; k_lo / k_hi with the largest / smallest LOYO k)
	yes_k10={}
	for var,t in thresholds:
		ok=valid[(var,t)]
		for scen in ["fact","cf"]:
			fdim="member" if (var=="DHW" and scen=="fact") else "real"
			pl=(fields[(var,scen)]>=t).mean(fdim).transpose("lead_month","Site_ID").values
			rules={"p50":np.full(pl.shape,0.5)}
			if SPEC and var=="Bleaching":
				for rname,K in [("k",KREG[t]),("k_lo",KMAX[t]),("k_hi",KMIN[t])]:
					rules[rname]=np.stack([pd.Series(models).map(K.xs(l+1,level="lead")).values.astype(float) for l in range(pl.shape[0])])
			elif SPEC:
				for rname,K in [("k",KD),("k_lo",KDMAX),("k_hi",KDMIN)]:
					rules[rname]=np.stack([kmap(K,t,region,l+1) for l in range(pl.shape[0])])
			yes_r={}
			for rname,kk in rules.items():
				yes_r[rname]=(pl>=kk)&ok[None,:]
			if SPEC:
				#nested k (see KN): 10% / DHW = k; 30%: own k AND the 10% k exposure of the same scenario
				if var=="Bleaching" and t==10:
					yes_k10[scen]=yes_r["k"]
				if var=="Bleaching" and t in KN:
					kn=np.stack([pd.Series(models).map(KN[t].xs(l+1,level="lead")).values.astype(float) for l in range(pl.shape[0])])
					yes_r["kn"]=(pl>=kn)&ok[None,:]&yes_k10[scen]
				else:
					yes_r["kn"]=yes_r["k"]
			for rname,yes in yes_r.items():
				for reg in regions:
					rsel=(np.ones(len(region),bool) if reg=="Global" else region==reg)&ok
					key=(reg,var,t,scen,rname)
					rcounts[key]=rcounts.get(key,0)+yes[:,rsel]@w[rsel]
	print("Part " + str(p) + " done")

P=pd.concat(rows,ignore_index=True)
P.to_csv(OUT_DIR + "pixel_metrics_" + tag + SUF + ".csv",index=False)

#Regional time series
ts=[]
for (reg,var,t,scen),c in counts.items():
	if nloc[(reg,var,t)]==0:
		continue
	pct=100*c/nloc[(reg,var,t)]
	for l in range(nlead):
		x=pct[:,l]
		ts.append(dict(region=reg,nlocations=ncount[(reg,var,t)],area_km2=nloc[(reg,var,t)],variable=var,threshold=t,scenario=scen,rule="realisations",
			lead_month=l+1,month=months[l],median=np.median(x),p05=np.quantile(x,0.05),p95=np.quantile(x,0.95)))
for (reg,var,t,scen,rname),c in rcounts.items():
	if nloc[(reg,var,t)]==0 or rname in ("k_lo","k_hi"):
		continue
	pct=100*c/nloc[(reg,var,t)]
	lo,hi=(100*rcounts[(reg,var,t,scen,"k_lo")]/nloc[(reg,var,t)],100*rcounts[(reg,var,t,scen,"k_hi")]/nloc[(reg,var,t)]) if rname=="k" else (pct,pct)
	for l in range(nlead):
		ts.append(dict(region=reg,nlocations=ncount[(reg,var,t)],area_km2=nloc[(reg,var,t)],variable=var,threshold=t,scenario=scen,rule=rname,
			lead_month=l+1,month=months[l],median=pct[l],p05=lo[l],p95=hi[l]))
pd.DataFrame(ts).to_csv(OUT_DIR + "region_timeseries_pixels_" + tag + SUF + ".csv",index=False)

#Summary table and FAFR curves (window l0-l1)
window=months[l0-1].strftime("%b %Y") + "-" + months[l1-1].strftime("%b %Y")
far_thresholds=np.round(np.arange(0,1.0001,0.01),2)
table=[]
curves=[]
for rule in (["k","p50"] if SPEC else ["p50"]):
	for var,t in thresholds:
		k=var + str(t)
		sx="_50" if (rule=="p50" and SPEC) else ""
		for reg in regions:
			s=P if reg=="Global" else P[P.region==reg]
			s=s[s["valid_" + k]]
			n=len(s)
			W=s.weight.values
			if n==0 or W.sum()==0:
				continue
			e=s["exposed_" + k + "_fact" + sx].values
			a=e & ~s["exposed_" + k + "_cf" + sx].values
			table.append(dict(window=window,rule=rule,region=reg,nlocations=n,area_km2=W.sum(),metric=var + " >= " + str(t) + ("%" if var=="Bleaching" else ""),
				pct_exposed=100*W@e/W.sum(),pct_of_exposed_attributable=100*(W@a)/max(W@e,1e-12),
				pct_attributable=100*W@a/W.sum(),pct_FAFR_gt_0p5=100*W@(s["FAFR_" + k].values>0.5)/W.sum()))
			for x in far_thresholds:
				curves.append(dict(rule=rule,region=reg,variable=var,threshold=t,FAFR_threshold=x,pct_sites=100*W@(s["FAFR_" + k].values>=x)/W.sum()))
table=pd.DataFrame(table)
table.to_csv(OUT_DIR + "forecast_stats_pixels_" + tag + "_leads" + str(l0) + "-" + str(l1) + SUF + ".csv",index=False)
pd.DataFrame(curves).to_csv(OUT_DIR + "FAFR_curves_pixels_" + tag + "_leads" + str(l0) + "-" + str(l1) + SUF + ".csv",index=False)
print(attrs)
pd.set_option("display.width",250)
print(table.drop(columns="window").round(1).to_string(index=False))
