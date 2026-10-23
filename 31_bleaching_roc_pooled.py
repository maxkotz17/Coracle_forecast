import numpy as np
import pandas as pd

#ROC area of heat-driven bleaching for surveys with >= 10% bleaching, pooled over all population-level
#surveys (Coracle), using the global impact model with observed DHW (lead 0) or forecast DHW for the
#survey month issued 1-7 months earlier (ensemble mean of the predicted bleaching of members 0-24).
#Strata by survey month: all / El Nino windows (ONI events extended by 6 months, as 24) / non-El Nino.
#Climatological reference ("lead" -1): the same score with each site's mean observed DHW for the survey's
#calendar month (1985-2024; 26 + survey_clim_dhw.csv), i.e. no year-specific information.
#95% intervals by resampling sites (surveys at a site are not independent).
#Run locally on 26_survey_forecast_dhw.py allpop output.

rng=np.random.default_rng(1)
nboot=500
thr=10
D="data/bleach_validation/"
S=pd.read_csv(D + "surveys_allpop.csv",low_memory=False).merge(pd.read_csv(D + "survey_clim_dhw.csv"),on="survey")
F=pd.read_parquet(D + "survey_forecast_dhw_allpop.parquet")
b=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
S["slope"]=b["DHW"]+b["DHW:abs_lat"]*S.Latitude_Degrees.abs()
S["y"]=S.Percent_Bleached>=thr
t=pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M")
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
S["elnino"]=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(c,"M")) for a,c in windows],axis=0)

F=F.merge(S[["survey","slope"]],on="survey")
F["pred"]=F.slope*F.dhw
G=F.groupby(["survey","lead_month"]).pred.mean().reset_index()
G=pd.concat([S[["survey"]].assign(lead_month=-1,pred=S.slope*S.clim_dhw),S[["survey"]].assign(lead_month=0,pred=S.slope*S.obs_cell),G],ignore_index=True)
#Score matrix: surveys x leads (0 = observed DHW)
M=G.pivot(index="survey",columns="lead_month",values="pred").loc[S.survey,list(range(-1,8))]
ok=M.notna().all(axis=1).values
S=S[ok].reset_index(drop=True)
M=M[ok].values

def auc(score,y,w):
	"""Weighted ROC area (weights = bootstrap counts); ties count half."""
	o=np.argsort(score,kind="mergesort")
	s,yy,ww=score[o],y[o],w[o]
	#Group ties
	_,start=np.unique(s,return_index=True)
	end=np.append(start[1:],len(s))
	wpos=np.where(yy,ww,0.0)
	wneg=np.where(~yy,ww,0.0)
	neg_below=0.0
	num=0.0
	for a,e in zip(start,end):
		p=wpos[a:e].sum()
		n=wneg[a:e].sum()
		num+=p*(neg_below+0.5*n)
		neg_below+=n
	return num/(wpos.sum()*wneg.sum())

sites=S.Site_ID.values
usites,site_idx=np.unique(sites,return_inverse=True)
strata={"All":np.ones(len(S),bool),"El Nino":S.elnino.values,"non-El Nino":~S.elnino.values}
rows=[]
point={(k,l):auc(M[sel,l+1],S.y.values[sel],np.ones(sel.sum())) for k,sel in strata.items() for l in range(-1,8)}
boot={key:[] for key in point}
for i in range(nboot):
	cnt=np.bincount(rng.integers(0,len(usites),len(usites)),minlength=len(usites)).astype(float)
	w=cnt[site_idx]
	for k,sel in strata.items():
		for l in range(-1,8):
			boot[(k,l)].append(auc(M[sel,l+1],S.y.values[sel],w[sel]))
for (k,l),v in point.items():
	rows.append(dict(stratum=k,lead=l,n=int(strata[k].sum()),n_bleached=int(S.y.values[strata[k]].sum()),
		auc=v,auc_lo=np.quantile(boot[(k,l)],0.025),auc_hi=np.quantile(boot[(k,l)],0.975)))
R=pd.DataFrame(rows)
R.to_csv("model_outputs/bleaching_roc_pooled.csv",index=False)
print(R.round(3).to_string(index=False))

#Within-event ROC: mean ROC area over region-years (site-based regions, 07) with >= 10 surveys with and
#>= 10 without bleaching >= 10%, i.e. which reefs bleach within an event, without between-year/region
#contrasts. 95% intervals by resampling region-years.
rm=pd.read_csv("model_outputs/region_map.csv").drop_duplicates("Ecoregion_Name")[["Ecoregion_Name","region"]]
S=S.merge(rm,on="Ecoregion_Name",how="left")
S["region"]=S.region.fillna("Other")
groups=[g.index.values for _,g in S.groupby(["region","Date_Year"]) if g.y.sum()>=10 and (~g.y).sum()>=10]
print(str(len(groups)) + " region-years, " + str(sum(len(g) for g in groups)) + " surveys")
ones=np.ones(len(S))
E=np.array([[auc(M[g,l+1],S.y.values[g],ones[g]) for l in range(-1,8)] for g in groups])
Bm=np.array([E[rng.integers(0,len(groups),len(groups))].mean(0) for i in range(nboot)])
W=pd.DataFrame({"lead":range(-1,8),"auc":E.mean(0),"auc_lo":np.quantile(Bm,0.025,axis=0),"auc_hi":np.quantile(Bm,0.975,axis=0),
	"n_events":len(groups),"n":sum(len(g) for g in groups)})
W.to_csv("model_outputs/bleaching_roc_within_event.csv",index=False)
print(W.round(3).to_string(index=False))
