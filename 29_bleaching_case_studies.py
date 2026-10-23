import numpy as np
import pandas as pd
import os

#Case-study validation of bleaching forecasts against bleaching surveys (all population-level surveys, Coracle):
#for major bleaching events in regions with enough surveys, does forecast heat-driven bleaching (Coracle global
#impact model x forecast DHW for the survey month, issued 1-7 months earlier) identify surveys with >= 10% bleaching?
# - forecast probability: fraction of the 25 members (0-24) with predicted bleaching >= 10%; "yes" if >= 0.5
# - benchmark "Observed": the impact model with observed CoralTemp DHW at the same location (perfect DHW forecast)
# - hit rate, false alarm ratio, frequency bias (forecast yes / observed yes), ROC area (ensemble-mean predicted
#   bleaching as score); 95% intervals by resampling sites within each case
#Predicted bleaching = (b_DHW + b_DHW:lat |lat|) DHW, i.e. heat-driven bleaching relative to DHW = 0.
#Run locally on 26_survey_forecast_dhw.py allpop output.

rng=np.random.default_rng(1)
nboot=500
thr=10
D="data/bleach_validation/"
S=pd.read_csv(D + "surveys_allpop.csv",low_memory=False)
F=pd.read_parquet(D + "survey_forecast_dhw_allpop.parquet")
rm=pd.read_csv("model_outputs/region_map.csv").drop_duplicates("Ecoregion_Name")[["Ecoregion_Name","region"]]
S=S.merge(rm,on="Ecoregion_Name",how="left")
S["region"]=S.region.fillna("Other")
b=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
S["slope"]=b["DHW"]+b["DHW:abs_lat"]*S.Latitude_Degrees.abs()
S["obs_bleach"]=S.Percent_Bleached>=thr

cases=[("Caribbean 2005","Caribbean",[2005]),("Coral Triangle 2010","Coral_Triangle",[2010]),
	("East Africa 2010","East_Africa",[2010]),("Coral Triangle 2016","Coral_Triangle",[2016]),
	("East Africa 2016","East_Africa",[2016]),("Great Barrier Reef 2016-17","GBR",[2016,2017]),
	("Coral Triangle 2019","Coral_Triangle",[2019]),("East Africa 2024","East_Africa",[2024])]

#Forecast probability and ensemble-mean predicted bleaching per survey and lead
F=F.merge(S[["survey","slope"]],on="survey")
F["pred"]=F.slope*F.dhw
G=F.groupby(["survey","lead_month"]).agg(prob=("pred",lambda x: (x>=thr).mean()),score=("pred","mean")).reset_index()
#Benchmark with observed DHW (deterministic)
O=S[["survey"]].assign(lead_month=0,score=S.slope*S.obs_cell)
O["prob"]=(O.score>=thr).astype(float)
G=pd.concat([O,G],ignore_index=True)

def auc(score,y):
	"""ROC area: probability that a bleached survey scores higher than a non-bleached one (ties count half)."""
	pos=score[y]
	neg=score[~y]
	if len(pos)==0 or len(neg)==0:
		return np.nan
	r=pd.Series(np.concatenate([pos,neg])).rank().values
	return (r[:len(pos)].sum()-len(pos)*(len(pos)+1)/2)/(len(pos)*len(neg))

def metrics(d):
	y=d.obs_bleach.values
	yes=d.prob.values>=0.5
	h=(yes&y).sum()
	m=(~yes&y).sum()
	fa=(yes&~y).sum()
	with np.errstate(divide="ignore",invalid="ignore"):
		return dict(hit_rate=h/(h+m) if h+m>0 else np.nan,false_alarm_ratio=fa/(h+fa) if h+fa>0 else np.nan,
			freq_bias=(h+fa)/(h+m) if h+m>0 else np.nan,auc=auc(d.score.values,y))

rows=[]
for name,reg,years in cases:
	c=S[(S.region==reg)&S.Date_Year.isin(years)][["survey","Site_ID","obs_bleach"]]
	sites=c.Site_ID.unique()
	for l in range(0,8):
		d=c.merge(G[G.lead_month==l],on="survey")
		point=metrics(d)
		#Resample sites within the case
		B=[]
		bysite={s:g for s,g in d.groupby("Site_ID")}
		for i in range(nboot):
			ss=rng.choice(sites,len(sites))
			B.append(metrics(pd.concat([bysite[s] for s in ss])))
		B=pd.DataFrame(B)
		r=dict(case=name,region=reg,lead=l,n=len(d),n_sites=len(sites),n_bleached=int(d.obs_bleach.sum()),**point)
		for k in point:
			r[k + "_lo"]=B[k].quantile(0.025)
			r[k + "_hi"]=B[k].quantile(0.975)
		rows.append(r)
R=pd.DataFrame(rows)
os.makedirs("model_outputs",exist_ok=True)
R.to_csv("model_outputs/bleaching_case_studies.csv",index=False)
pd.set_option("display.width",250)
show=R[R.lead.isin([0,1,3,5,7])][["case","lead","n","n_bleached","hit_rate","false_alarm_ratio","freq_bias","auc"]]
print(show.round(2).to_string(index=False))
