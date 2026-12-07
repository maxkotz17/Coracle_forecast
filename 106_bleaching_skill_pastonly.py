import os
import sys
import numpy as np
import pandas as pd
from coracle_utils import provinces_for,FORECAST_PROVINCES
from impact import Impact,drop_excluded,heat_driven_obs,threshold_arg
from skillplots import leads
from skilltests import survey_scores,timing_rows,k_tuned

#Bleaching hindcast skill of the past-only test (user 2026-11-18; 2026-12-06 version with >= 10% and >= 30%, significance and anomaly correlation; previous:
#legacy/106_bleaching_past_only.py): every test year Y of 2016-2024 is forecast with the survey DHW of the bias adjustment fit_2002-(Y-1) (103), impact models fitted on the
#surveys before Y with the form chosen on those surveys (105, model_outputs/pastmix_<Y>/), k tuned per province and lead on the surveys before Y (at each threshold,
#same fit's DHW) and the climatology of the observed DHW at the survey location and calendar month in the years before Y (its own k tuned the same way). Provinces per
#threshold: coracle_utils.provinces_for (no NW Pacific at >= 30%). Target: observed heat-driven bleaching (heat_driven_obs).
#Scores, year-swap tests (9 years: all 512 swaps, exact) and anomaly correlation: skilltests.py, pooled over the test years, strata all / El Nino / non-El Nino.
#Significance only for all surveys together (user 2026-12-07): no tests within El Nino / non-El Nino periods (3 and 8 years, most events in a few of them), for either design below.
#Comparison (design "leaveout_2016-2024"): the leave-out test (75) on the same test years, with its own climatology and k.
#Usage: python 106_bleaching_skill_pastonly.py (both thresholds) -> model_outputs/past_only/t<10|30>/skill_vs_clim.csv, surveys.parquet; bleaching_models.csv

OUT="model_outputs/past_only/"
N_REAL=1000
nmem=25
L=[0]+list(leads)
THRS=[10,30]
TEST=list(range(2016,2025))
D="data/bleach_validation/"
S=drop_excluded(pd.read_csv(D + "surveys_v2.csv",low_memory=False).merge(pd.read_csv(D + "survey_clim_dhw_v2.csv"),on="survey"))
Fm=pd.read_parquet(D + "survey_forecast_dhw_v2.parquet").pivot_table(index="survey",columns=["lead_month","member"],values="dhw")
S=S[S.survey.isin(Fm.dropna().index)&S.obs_cell.notna()&S.clim_dhw.notna()].reset_index(drop=True)
S["region"]=S.coord_id.map(pd.read_csv("data/location_regions.csv").set_index("coord_id").region)
S=S[S.region.isin(FORECAST_PROVINCES)].reset_index(drop=True)
n=len(S)
yr,reg=S.Date_Year.values,S.region.values.astype(str)
obs_adj=heat_driven_obs(S,"v2_mixed")
t=pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M")
el=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")) for a,b in [("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]],axis=0)
season=yr+((S.Latitude_Degrees.values<0)&(S.Date_Month.values>=7))
site=(S.dataset.fillna("coracle").astype(str)+"_"+S.Site_ID.astype(str)).values
member_idx=np.arange(N_REAL)%nmem
Z=np.load(D + "survey_dhw_allyears.npz")
pidx={(int(c),int(mm)):i for i,(c,mm) in enumerate(Z["pairs"])}
PI=np.array([pidx[(int(c),int(mm))] for c,mm in zip(S.coord_id,S.Date_Month)])
def fit_dhw(fit):
	G=pd.read_parquet(D + "expanding/survey_forecast_dhw_fit_2002-" + str(fit) + ".parquet")
	G=G[G.member<nmem].pivot_table(index="survey",columns=["lead_month","member"],values="dhw").reindex(S.survey)
	assert not G.isna().any(axis=None),"surveys without forecasts in fit " + str(fit)
	return {0:S.obs_cell.values[:,None],**{l:G[l].values for l in leads}}
def draws(IM):
	rng=np.random.default_rng(1)
	coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
	vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
	rng.multivariate_normal(np.zeros(2),vcov,size=N_REAL)    #as 47: same random stream
	return IM.draws(N_REAL,rng)

#### Forecasts and climatology of every test year ####
p={T:{l:np.full(n,np.nan) for l in L} for T in THRS}
yes={T:{l:np.zeros(n,bool) for l in L} for T in THRS}
s={l:np.full(n,np.nan) for l in L}
s_clim=np.full(n,np.nan)
yes_clim={T:np.zeros(n,bool) for T in THRS}
yes50_clim={T:np.zeros(n,bool) for T in THRS}
forms=[]
for Y0 in TEST:
	te=yr==Y0
	m=yr<=Y0
	IM=Impact("pastmix_" + str(Y0))
	forms.append(dict(test_year=Y0,**{r:IM.form[r] for r in FORECAST_PROVINCES}))
	eps=draws(IM)
	models=IM.model_of(S.coord_id.values[m])
	DHW=fit_dhw(Y0-1)
	split={Y0:(te[m],(yr<Y0)[m])}
	for l in L:
		B=IM.bleach(DHW[l][m][:,member_idx] if l else np.broadcast_to(DHW[0][m],(m.sum(),N_REAL)),models,eps=eps)
		s[l][te]=B.mean(1)[te[m]]
		for T in THRS:
			q=(B>=T).mean(1)
			p[T][l][te]=q[te[m]]
			yes[T][l][te]=(q>=k_tuned(q,obs_adj[m]>=T,reg[m],split))[te[m]]
	exc,tot,cnt={T:np.zeros(m.sum()) for T in THRS},np.zeros(m.sum()),np.zeros(m.sum())
	for j,Yc in enumerate(Z["years"]):
		dhw=Z["obs"][PI[m],j]
		ok=np.isfinite(dhw)&(yr[m]!=Yc)
		if Yc>=Y0 or not ok.any():
			continue
		B=IM.bleach(np.broadcast_to(dhw[ok][:,None],(ok.sum(),N_REAL)),models[ok],eps=eps)
		for T in THRS:
			exc[T][ok]+=(B>=T).mean(1)
		tot[ok]+=B.mean(1)
		cnt[ok]+=1
	s_clim[te]=(tot/cnt)[te[m]]
	for T in THRS:
		q=exc[T]/cnt
		yes50_clim[T][te]=(q>=0.5)[te[m]]
		yes_clim[T][te]=(q>=k_tuned(q,obs_adj[m]>=T,reg[m],split))[te[m]]
	print(Y0,int(te.sum()),"surveys; events",{T:int((obs_adj[te]>=T).sum()) for T in THRS},flush=True)
os.makedirs(OUT,exist_ok=True)
pd.DataFrame(forms).to_csv(OUT + "bleaching_models.csv",index=False)

#### Scores ####
pd.set_option("display.width",250)
for T in THRS:
	od=OUT + "t" + str(T) + "/"
	os.makedirs(od,exist_ok=True)
	m=np.isin(yr,TEST)&np.isin(reg,provinces_for("Bleaching",T))
	y=obs_adj>=T
	strata=lambda a:{"All":np.ones(a.sum(),bool),"El Nino":el[a],"non-El Nino":~el[a]}
	rows=survey_scores(y[m],yr[m],strata(m),{l:(s[l][m],p[T][l][m]>=0.5,yes[T][l][m]) for l in L},(s_clim[m],yes50_clim[T][m],yes_clim[T][m]),design="pastonly")
	rows+=timing_rows(reg[m],season[m],site[m],el[m],obs_adj[m],{l:s[l][m] for l in L},design="pastonly")[0]
	#Leave-out test on the same years (surveys with leave-5-years-out forecasts at every lead)
	LO="model_outputs/v2_mixed/l5yo/" + ("" if T==10 else "t" + str(T) + "/")
	Q=pd.read_parquet(LO + "survey_prob.parquet").set_index("survey").reindex(S.survey)
	C=pd.read_parquet(LO + "clim_loyo_survey.parquet").set_index("survey").reindex(S.survey)
	K=pd.read_csv(LO + "bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
	a=m&np.isfinite(Q[["p_" + str(l) for l in L]].values).all(1)
	ql={l:Q["p_" + str(l)].values[a] for l in L}
	rows+=survey_scores(y[a],yr[a],strata(a),{l:(Q["s_" + str(l)].values[a],ql[l]>=0.5,ql[l]>=K.reindex(list(zip(reg[a],np.full(a.sum(),l),yr[a]))).values) for l in L},
		(C.s_clim.values[a],C.yes50_clim.values[a].astype(bool),C.yes_clim.values[a].astype(bool)),design="leaveout_2016-2024")
	rows+=timing_rows(reg[a],season[a],site[a],el[a],obs_adj[a],{l:Q["s_" + str(l)].values[a] for l in L},design="leaveout_2016-2024")[0]
	R=pd.DataFrame(rows)
	R.loc[R.stratum!="All",["p_value","significant"]]=np.nan
	R.to_csv(od + "skill_vs_clim.csv",index=False)
	pd.DataFrame(dict(survey=S.survey.values[m],year=yr[m],region=reg[m],elnino=el[m],obs_heat_driven=obs_adj[m],s_clim=s_clim[m],yes_clim=yes_clim[T][m],yes50_clim=yes50_clim[T][m],
		**{"yes_" + str(l):yes[T][l][m] for l in L},**{"p_" + str(l):p[T][l][m] for l in L},**{"s_" + str(l):s[l][m] for l in L})).to_parquet(od + "surveys.parquet",index=False)
	print(">=",T,"%:",int(m.sum()),"surveys past-only,",int(a.sum()),"leave-out")
	x=R[(R.stratum=="All")&R.metric.isin(["anom_corr","roc","sedi_P1","sedi_P2","freq_bias_P2"])]
	for c in ["value","clim","p_value"]:
		print(c,"\n",x.pivot_table(index=["design","metric"],columns="lead",values=c).round(3).to_string())
m30,m10=[pd.read_parquet(OUT + "t" + str(T) + "/surveys.parquet").set_index("survey") for T in (30,10)]
m10=m10.loc[m30.index]
print("30% calls without a 10% call (%):",[round(100*(m30["yes_" + str(l)]&~m10["yes_" + str(l)]).sum()/max(m30["yes_" + str(l)].sum(),1),2) for l in L])
