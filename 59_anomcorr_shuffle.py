import numpy as np
import pandas as pd
import sys
from coracle_utils import hindcast_only,product_arg

#Significance of the regional anomaly correlation of the % of reef cells with DHW >= 4 (Fig. 1b; 24_skill_metrics.py:
#member-median vs observed %, each minus its own calendar-month / lead climatology, all target months) against random
#forecasts, as 56/58 (Jacox et al. 2022): target years shuffled (one permutation per random forecast, shared by all
#regions, calendar months and leads); each target month of year Y gets the forecast anomaly of the same calendar month
#and lead in the donor year; observations unchanged; pairs without a donor forecast dropped. 1000 random forecasts; significant = above their 95th percentile (one-sided).
#Input: data/skill/regional_pct_timeseries.csv (24). Output: data/skill/anomcorr_shuffle_significance.csv. Run locally.

NSH=1000
rng=np.random.default_rng(13)
rng_non=np.random.default_rng(14)
#Argument l5yo (user 2026-11-20): leave-5-years-out bias adjustment, data/skill/l5yo/ (24 fit=l5yo) in and out
PROD,PSUB=product_arg(sys.argv[1:])
T=pd.read_csv("data/skill/" + PSUB + "regional_pct_timeseries.csv",parse_dates=["init","target"])
T=T[T.threshold==4]
T=hindcast_only(T,"target")
T["target"]=T.target.dt.to_period("M")
T=T.dropna(subset=["fc_median_anom","obs_pct_anom"])
years=np.arange(T.target.dt.year.min(),T.target.dt.year.max()+1)
Ny=len(years)
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
ym=pd.PeriodIndex.from_fields(year=np.repeat(years,12),month=np.tile(np.arange(1,13),Ny),freq="M")
EN=np.any([(ym>=pd.Period(a,"M"))&(ym<=pd.Period(b,"M")) for a,b in windows],axis=0).reshape(Ny,12)
rows=[]
for (r,l),g in T.groupby(["region","lead_month"]):
	F=np.full((Ny,12),np.nan)
	Ob=np.full((Ny,12),np.nan)
	yi=g.target.dt.year.values-years[0]
	mi=g.target.dt.month.values-1
	F[yi,mi]=g.fc_median_anom.values
	Ob[yi,mi]=g.obs_pct_anom.values
	#Strata by target month: all, and El Nino windows only (user 2026-10-30; anomalies as for all months)
	#non-El Nino (user 2026-11-11, Figure 1b by stratum): own generator so the earlier strata keep their permutations
	for stratum,M,rg in [("all",np.ones((Ny,12),bool),rng),("El Nino",EN,rng),("non El Nino",~EN,rng_non)]:
		def corr(perm):
			f=F[perm]
			ok=np.isfinite(f)&np.isfinite(Ob)&M
			return np.corrcoef(f[ok],Ob[ok])[0,1]
		v=corr(np.arange(Ny))
		nv=np.array([corr(rg.permutation(Ny)) for b in range(NSH)])
		q=np.nanquantile(nv,0.95)     #one-sided 5% (user 2026-11-01)
		rows.append(dict(region=r,lead_month=l,stratum=stratum,anom_corr=v,null_median=np.nanmedian(nv),null_p975=q,
			p_value=(np.sum(nv>=v)+1)/(np.isfinite(nv).sum()+1),significant=bool(v>q),max_obs_pct=g.obs_pct.max()))
R=pd.DataFrame(rows)
R.to_csv("data/skill/" + PSUB + "anomcorr_shuffle_significance.csv",index=False)
print(R.pivot_table(index=["stratum","region"],columns="lead_month",values="anom_corr").round(2).to_string())
