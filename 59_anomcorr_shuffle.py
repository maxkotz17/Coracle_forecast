import numpy as np
import pandas as pd
from coracle_utils import hindcast_only

#Significance of the regional anomaly correlation of the % of reef cells with DHW >= 4 (Fig. 1b; 24_skill_metrics.py:
#member-median vs observed %, each minus its own calendar-month / lead climatology, all target months) against random
#forecasts, as 56/58 (Jacox et al. 2022): target years shuffled (one permutation per random forecast, shared by all
#regions, calendar months and leads); each target month of year Y gets the forecast anomaly of the same calendar month
#and lead in the donor year; observations unchanged; pairs without a donor forecast dropped. 1000 random forecasts.
#Input: data/skill/regional_pct_timeseries.csv (24). Output: data/skill/anomcorr_shuffle_significance.csv. Run locally.

NSH=1000
rng=np.random.default_rng(13)
T=pd.read_csv("data/skill/regional_pct_timeseries.csv",parse_dates=["init","target"])
T=T[T.threshold==4]
T=hindcast_only(T,"target")
T["target"]=T.target.dt.to_period("M")
T=T.dropna(subset=["fc_median_anom","obs_pct_anom"])
years=np.arange(T.target.dt.year.min(),T.target.dt.year.max()+1)
Ny=len(years)
rows=[]
for (r,l),g in T.groupby(["region","lead_month"]):
	F=np.full((Ny,12),np.nan)
	Ob=np.full((Ny,12),np.nan)
	yi=g.target.dt.year.values-years[0]
	mi=g.target.dt.month.values-1
	F[yi,mi]=g.fc_median_anom.values
	Ob[yi,mi]=g.obs_pct_anom.values
	def corr(perm):
		f=F[perm]
		ok=np.isfinite(f)&np.isfinite(Ob)
		return np.corrcoef(f[ok],Ob[ok])[0,1]
	v=corr(np.arange(Ny))
	nv=np.array([corr(rng.permutation(Ny)) for b in range(NSH)])
	q=np.nanquantile(nv,0.975)
	rows.append(dict(region=r,lead_month=l,anom_corr=v,null_median=np.nanmedian(nv),null_p975=q,
		p_value=(np.sum(nv>=v)+1)/(np.isfinite(nv).sum()+1),significant=bool(v>q),max_obs_pct=g.obs_pct.max()))
R=pd.DataFrame(rows)
R.to_csv("data/skill/anomcorr_shuffle_significance.csv",index=False)
print(R.pivot_table(index="region",columns="lead_month",values=["anom_corr","null_p975"]).round(2).to_string())
