import numpy as np
import pandas as pd
import glob
import sys
from coracle_utils import *

#Skill of the forecast DHW from the hindcast counts (23_hindcast_counts.py), per region (and Global)
#and per MEOW ecoregion, lead month, threshold and stratum of target month:
#  all; El Nino (ONI-based events extended by 6 months after their end, from 6 months before onset,
#  pooled: 1997/98, 2009/10, 2015/16, 2023/24); non-El Nino.
# - cell level (25-member subsample): hit rate, false alarm ratio, false alarm rate (forecast and
#   persistence), Brier score, Brier skill score vs climatology and vs persistence, DHW correlation
# - regional % of cells exceeding (per member): correlation and RMSE of the member-median % with the
#   observed % across initializations
# - 95% intervals by resampling target years; m25 vs m51 for the 2023/24 window (inits from 2017)
#Usage: python 24_skill_metrics.py [n bootstrap, default 200] [fit=l5yo] (leave-5-years-out product: inputs and outputs in OUT_DIR/skill/l5yo/)

nboot=int(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1].isdigit() else 200
D=OUT_DIR + "skill/" + skill_sub(fit_arg(sys.argv[1:]))
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]

C=hindcast_only(pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D + "counts_*.parquet"))]))
M=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D + "member_counts_*.parquet"))])
M=M[(pd.DatetimeIndex(M.init).to_period("M")-HINDCAST_END).map(lambda d:d.n)+M.lead_month.values-1<=0]
codes=pd.read_csv(D + "ecoregion_codes.csv")
eco_region=pd.read_csv("data/pixel_map.csv").drop_duplicates("ECOREGION").set_index("ECOREGION").region
codes["region"]=codes.ECOREGION.map(eco_region)
C=C.merge(codes,on="eco")
M=M.merge(codes,on="eco")
#Forecast coral reef provinces only (user 2026-11-03; Global = their sum)
C=C[C.region.isin(FORECAST_PROVINCES)]
M=M[M.region.isin(FORECAST_PROVINCES)]

#Figure 1a (moved from the removed 32_dhw_roc.py, 2026-11-03): global % of cells with forecast "yes" (>= 50% of the 25
#members, 23's fc_yes) and with observed exceedance, per initialization and lead -> skill/global_pct_by_init.csv
G=C[C.ens=="m25"].groupby(["init","lead_month","target","threshold"])[["n","obs_yes","fc_yes"]].sum().reset_index()
G["fc_pct"]=100*G.fc_yes/G.n
G["obs_pct"]=100*G.obs_yes/G.n
G.to_csv(D + "global_pct_by_init.csv",index=False)

def in_windows(t):
	t=pd.DatetimeIndex(t).to_period("M")
	out=np.zeros(len(t),bool)
	for a,b in windows:
		out|=(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M"))
	return out
def in_windows_one(t,a,b):
	t=pd.DatetimeIndex(t).to_period("M")
	return np.asarray((t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")))
C["elnino"]=in_windows(C.target)
C["year"]=pd.DatetimeIndex(C.target).year
strata={"all":lambda d: np.ones(len(d),bool),"El Nino":lambda d: d.elnino.values,"non El Nino":lambda d: ~d.elnino.values,
	#Ensemble-size comparison (m25 vs m51): 2023/24 window, where both are available
	"2023/24 window":lambda d: d.elnino.values&(pd.DatetimeIndex(d.target)>=pd.Timestamp("2022-11-01"))}
#Each El Nino window separately (1997/98 forecasts are over-dispersed towards the 2002-2025 bias-adjustment baseline)
for (a,b),name in zip(windows,["El Nino 1997/98","El Nino 2009/10","El Nino 2015/16","El Nino 2023/24"]):
	strata[name]=(lambda a,b: lambda d: in_windows_one(d.target,a,b))(a,b)

sumcols=["n","obs_yes","fc_yes","hits","misses","fa","bs_f","bs_p","bs_c","p_yes","p_hits","p_fa","p_misses",
	"sx","sy","sxx","syy","sxy","spx","spxx","spxy"]

def metrics(s):
	"""Cell-level metrics from summed counts (Series or DataFrame)."""
	cn=s.n-s.hits-s.misses-s.fa
	pcn=s.n-s.p_hits-s.p_misses-s.p_fa
	corr=lambda x,xx,xy: (s.n*xy-x*s.sy)/np.sqrt((s.n*xx-x**2)*(s.n*s.syy-s.sy**2))
	with np.errstate(divide="ignore",invalid="ignore"):
		return pd.DataFrame({"n":s.n,"obs_freq":s.obs_yes/s.n,
			"freq_bias":s.fc_yes/s.obs_yes,"pers_freq_bias":s.p_yes/s.obs_yes,
			"hit_rate":s.hits/(s.hits+s.misses),"false_alarm_ratio":s.fa/(s.hits+s.fa),"false_alarm_rate":s.fa/(s.fa+cn),
			"pers_hit_rate":s.p_hits/(s.p_hits+s.p_misses),"pers_false_alarm_ratio":s.p_fa/(s.p_hits+s.p_fa),
			"pers_false_alarm_rate":s.p_fa/(s.p_fa+pcn),
			"brier":s.bs_f/s.n,"bss_clim":1-s.bs_f/s.bs_c,"bss_pers":1-s.bs_f/s.bs_p,
			"dhw_corr":corr(s.sx,s.sxx,s.sxy),"pers_dhw_corr":corr(s.spx,s.spxx,s.spxy)})

def by_unit(d,unit):
	"""Sums per unit (region incl. Global, or ecoregion), lead, threshold and year."""
	keys=["lead_month","threshold","year"]
	if unit=="region":
		g=pd.concat([d.groupby(["region"]+keys)[sumcols].sum().reset_index(),
			d.groupby(keys)[sumcols].sum().reset_index().assign(region="Global")])
		return g.rename(columns={"region":"unit"})
	return d.groupby(["ECOREGION"]+keys)[sumcols].sum().reset_index().rename(columns={"ECOREGION":"unit"})

rng=np.random.default_rng(1)
out=[]
for ens in ["m25","m51"]:
	d0=C[C.ens==ens]
	for sname,sfun in strata.items():
		if ens=="m51" and sname!="2023/24 window":
			continue
		d=d0[sfun(d0)]
		for unit in ["region","ecoregion"]:
			Y=by_unit(d,unit)
			G=Y.groupby(["unit","lead_month","threshold"])
			point=metrics(G[sumcols].sum()).reset_index()
			if unit=="region":
				#Bootstrap over target years
				years=np.sort(Y.year.unique())
				boots=[]
				for b in range(nboot):
					w=pd.Series(rng.choice(years,len(years)),name="year").value_counts()
					Yb=Y.merge(w.rename("w"),left_on="year",right_index=True)
					Yb[sumcols]=Yb[sumcols].mul(Yb.w,axis=0)
					boots.append(metrics(Yb.groupby(["unit","lead_month","threshold"])[sumcols].sum()))
				B=pd.concat(boots,keys=range(nboot),names=["boot"])
				lo=B.groupby(level=[1,2,3]).quantile(0.025).add_suffix("_lo").reset_index()
				hi=B.groupby(level=[1,2,3]).quantile(0.975).add_suffix("_hi").reset_index()
				point=point.merge(lo,on=["unit","lead_month","threshold"]).merge(hi,on=["unit","lead_month","threshold"])
			out.append(point.assign(ens=ens,stratum=sname,level=unit))
skill=pd.concat(out)
skill.to_csv(D + "skill_cells.csv",index=False)

#Regional % of cells exceeding: member-median forecast vs observed, per initialization
obs=C[C.ens=="m25"]
reg_obs=pd.concat([obs.groupby(["region","init","lead_month","threshold","target","elnino"])[["n","obs_yes","p_yes"]].sum().reset_index(),
	obs.groupby(["init","lead_month","threshold","target","elnino"])[["n","obs_yes","p_yes"]].sum().reset_index().assign(region="Global")])
Mm=M[(M.ens=="m25")]
reg_fc=pd.concat([Mm.groupby(["region","init","lead_month","threshold","member"]).fc_count.sum().reset_index(),
	Mm.groupby(["init","lead_month","threshold","member"]).fc_count.sum().reset_index().assign(region="Global")])
reg=reg_fc.merge(reg_obs,on=["region","init","lead_month","threshold"])
reg["fc_pct"]=100*reg.fc_count/reg.n
ts=reg.groupby(["region","init","lead_month","threshold","target","elnino"]).agg(
	fc_median=("fc_pct","median"),fc_p05=("fc_pct",lambda x: np.quantile(x,0.05)),fc_p95=("fc_pct",lambda x: np.quantile(x,0.95)),
	n=("n","first"),obs_yes=("obs_yes","first"),p_yes=("p_yes","first")).reset_index()
ts["obs_pct"]=100*ts.obs_yes/ts.n
ts["pers_pct"]=100*ts.p_yes/ts.n
#Anomalies relative to each series' own mean for the target calendar month and lead (removes the
#seasonal cycle, which otherwise dominates correlations of regional % exceeding). Each series uses its own
#climatology: subtracting a shared climatology creates spurious correlation when both series are ~0.
ts["cal"]=pd.DatetimeIndex(ts.target).month
for c in ["obs_pct","fc_median","pers_pct"]:
	ts[c + "_anom"]=ts[c]-ts.groupby(["region","threshold","lead_month","cal"])[c].transform("mean")
#Minimum observed exposure (max % of cells exceeding within a stratum) for reporting correlations
MIN_OBS_PCT=10
ts.to_csv(D + "regional_pct_timeseries.csv",index=False)

rows=[]
for (r,l,t),g in ts.groupby(["region","lead_month","threshold"]):
	tg=pd.DatetimeIndex(g.target)
	ev_strata=[(name,in_windows_one(tg,a,b)) for (a,b),name in zip(windows,["El Nino 1997/98","El Nino 2009/10","El Nino 2015/16","El Nino 2023/24"])]
	for sname,sel in [("all",np.ones(len(g),bool)),("El Nino",g.elnino.values),("non El Nino",~g.elnino.values)]+ev_strata:
		h=g[sel].dropna(subset=["fc_median","obs_pct","pers_pct"])
		#Correlations only where the region was meaningfully exposed in the stratum
		if h.obs_pct.max()<MIN_OBS_PCT:
			h=h.iloc[:0]
		rows.append(dict(region=r,lead_month=l,threshold=t,stratum=sname,n_inits=len(h),max_obs_pct=g[sel].obs_pct.max(),
			corr=np.corrcoef(h.fc_median,h.obs_pct)[0,1],pers_corr=np.corrcoef(h.pers_pct,h.obs_pct)[0,1],
			anom_corr=np.corrcoef(h.fc_median_anom,h.obs_pct_anom)[0,1],pers_anom_corr=np.corrcoef(h.pers_pct_anom,h.obs_pct_anom)[0,1],
			rmse=np.sqrt(np.mean((h.fc_median-h.obs_pct)**2)),pers_rmse=np.sqrt(np.mean((h.pers_pct-h.obs_pct)**2)),
			bias=np.mean(h.fc_median-h.obs_pct)))
pd.DataFrame(rows).to_csv(D + "skill_regional_pct.csv",index=False)

pd.set_option("display.width",250)
show=skill[(skill.level=="region")&(skill.unit=="Global")&(skill.ens=="m25")]
print(show[["stratum","lead_month","threshold","hit_rate","false_alarm_ratio","pers_hit_rate","bss_clim","bss_pers","dhw_corr"]].round(2).to_string(index=False))
