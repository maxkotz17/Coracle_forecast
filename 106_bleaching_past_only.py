import os
import sys
import glob
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from impact import Impact,drop_excluded,heat_driven_obs
from skillplots import leads,yesno_metrics
from coracle_utils import PAST_ONLY_TEST

#Rolling past-only ("no future data") bleaching skill (user 2026-11-18; one of the two independent hindcast tests, 2026-11-20): every test
#year Y (2016-2024) is forecast with the survey DHW of the expanding-window bias adjustment fit_2002-(Y-1) (Andreas; 103), impact
#models fitted on the surveys before Y with the form chosen by Delta BIC on those surveys (105, model_outputs/pastmix_<Y>/), k tuned on
#the surveys before Y with the forecast DHW of the same fit (per province and lead, frequency bias 1; the 30% rule = k tuned at 30%,
#not nested, user 2026-11-20), past-only climatology (observed DHW at the survey location and calendar month in the years before Y;
#its own k, and its 50% rule) and scored on the surveys of Y only, pooled over the five forecast provinces, observed heat-driven
#bleaching >= 30% (heat_driven_obs, full-fit v2_mixed baseline = the main validation target); pooled over all test years ("All": one
#contingency table / ROC over every test survey) and per year (years with fewer than MIN_EV events only in the pooled row). Reference
#rows: the leave-one-year-out v2_mixed validation (47 / 41, LOYO k) and its LOYO climatology on the same surveys, and the leave-out test
#(user 2026-11-20: "L5YO mixed" = 47 / 41 l5yo t30, leave-5-years-out DHW, LOYO models and k; surveys without L5YO forecasts at a lead
#are left out of that row), so that 108 i can show the leave-out test on the test years 2016-2024. No significance tests.
#The frozen expanding-window design, the linear-model sensitivity (101's past_<Y> fits) and this script's own figure / table were
#removed in the clean-up of 2026-11-20 (git history); the results are shown by 108 (panel i) and 78 pastonly.
#Usage: python 106_bleaching_past_only.py [rows=2017,2019,...]
#Inputs: data/bleach_validation/expanding/survey_forecast_dhw_fit_2002-<end>.parquet (103, from the HPC), model_outputs/pastmix_*/
#Outputs: model_outputs/past_only/bleaching_rolling.csv (scores), bleaching_rolling_models.csv (model forms),
#bleaching_rolling_surveys.parquet (per-survey predictions: yes_<lead> tuned k, p30_<lead> for the 50% rule, s_<lead>, climatology)

OUT="model_outputs/past_only/"
os.makedirs(OUT,exist_ok=True)
N_REAL=1000
nmem=25
L=[0]+list(leads)
THRS=[10,30]
T=30
MIN_EV=30
PROV=["Caribbean","GBR","NW_Pacific","Coral_Triangle","Western_Indian_Ocean"]
kgrid=np.round(np.arange(0.01,1.0001,0.01),2)
E="data/bleach_validation/expanding/"
FITS=sorted(int(f.split("fit_2002-")[1][:4]) for f in glob.glob(E + "survey_forecast_dhw_fit_2002-*.parquet"))

D="data/bleach_validation/"
S=drop_excluded(pd.read_csv(D + "surveys_v2.csv",low_memory=False).merge(pd.read_csv(D + "survey_clim_dhw_v2.csv"),on="survey"))
F=pd.read_parquet(D + "survey_forecast_dhw_v2.parquet")
Fm=F.pivot_table(index="survey",columns=["lead_month","member"],values="dhw")
S=S[S.survey.isin(Fm.dropna().index)&S.obs_cell.notna()&S.clim_dhw.notna()].reset_index(drop=True)
S["region"]=S.coord_id.map(pd.read_csv("data/location_regions.csv").set_index("coord_id").region)
S=S[S.region.isin(PROV)].reset_index(drop=True)
n=len(S)
yr=S.Date_Year.values
reg=S.region.values
tix=(yr-1985)*12+S.Date_Month.values.astype(int)-1               #survey (target) month index from 1985-01
obs_adj=heat_driven_obs(S,"v2_mixed")
Y={t:obs_adj>=t for t in THRS}
member_idx=np.arange(N_REAL)%nmem
Z=np.load(D + "survey_dhw_allyears.npz")
pidx={(int(c),int(mm)):i for i,(c,mm) in enumerate(Z["pairs"])}
PI=np.array([pidx[(int(c),int(mm))] for c,mm in zip(S.coord_id,S.Date_Month)])
YEND=int(yr.max())
ROWS=[f+1 for f in FITS if f+1<=YEND]
a=next((x for x in sys.argv[1:] if x.startswith("rows=")),None)
if a:
	ROWS=[y for y in map(int,a[5:].split(",")) if y in ROWS]
print("Fits:",FITS,"; start years:",ROWS,"; test rule:",PAST_ONLY_TEST,flush=True)

def fit_dhw(fit):
	G=pd.read_parquet(E + "survey_forecast_dhw_fit_2002-" + str(fit) + ".parquet")
	G=G[G.member<nmem].pivot_table(index="survey",columns=["lead_month","member"],values="dhw").reindex(S.survey)
	miss=int(G.isna().any(axis=1).sum())
	assert miss==0,str(miss) + " surveys without forecasts in fit " + str(fit)
	out={l:G[l].values for l in leads}
	out[0]=S.obs_cell.values[:,None]
	return out
def draws(IM):
	rng=np.random.default_rng(1)
	coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
	vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
	rng.multivariate_normal(np.zeros(2),vcov,size=N_REAL)    #as 47 / 102: same random stream
	return IM.draws(N_REAL,rng)
def realise(IM,DHW,m):
	eps=draws(IM)
	models=IM.model_of(S.coord_id.values[m])
	p={t:{} for t in THRS}
	s={}
	for l in L:
		dhw=DHW[l][m][:,member_idx] if l>0 else np.broadcast_to(DHW[0][m],(m.sum(),N_REAL))
		B=IM.bleach(dhw,models,eps=eps)
		for t in THRS:
			p[t][l]=(B>=t).mean(1)
		s[l]=B.mean(1)
	return p,s
def clim(IM,m,cut):
	eps=draws(IM)
	models=IM.model_of(S.coord_id.values[m])
	ym=yr[m]
	pi=PI[m]
	exc={t:np.zeros(m.sum()) for t in THRS}
	tot,cnt=np.zeros(m.sum()),np.zeros(m.sum())
	for j,Yr in enumerate(Z["years"]):
		if Yr>=cut:
			continue
		dhw=Z["obs"][pi,j]
		ok=np.isfinite(dhw)&(ym!=Yr)
		if not ok.any():
			continue
		B=IM.bleach(np.broadcast_to(dhw[ok][:,None],(ok.sum(),N_REAL)),models[ok],eps=eps)
		for t in THRS:
			exc[t][ok]+=(B>=t).sum(1)
		tot[ok]+=np.nansum(B,1)
		cnt[ok]+=np.isfinite(B).sum(1)
	return {t:exc[t]/cnt for t in THRS},tot/cnt
def k_train(p,yy,g,train):
	k=np.full(len(p),0.5)
	for r in np.unique(g):
		tr=train&(g==r)
		if yy[tr].sum()>0:
			fb=np.array([(p[tr]>=kk).sum() for kk in kgrid])/yy[tr].sum()
			k[g==r]=kgrid[np.argmin(np.abs(fb-1))]
	return k
def k_loyo(p,yy):
	k=np.full(n,0.5)
	for r in np.unique(reg):
		gi=reg==r
		for Yr in np.unique(yr[gi]):
			tr=gi&(yr!=Yr)
			if yy[tr].sum()>0:
				fb=np.array([(p[tr]>=kk).sum() for kk in kgrid])/yy[tr].sum()
				k[gi&(yr==Yr)]=kgrid[np.argmin(np.abs(fb-1))]
	return k
def auc(score,yy):
	r=rankdata(score)
	npos=yy.sum()
	if npos==0 or npos==len(yy):
		return np.nan
	return (r[yy].sum()-npos*(npos+1)/2)/(npos*(len(yy)-npos))
def scores(yes,score,yy):
	mt=yesno_metrics((yes&yy).sum(),(~yes&yy).sum(),(yes&~yy).sum(),(~yes&~yy).sum())
	return dict(roc=auc(score,yy),n_lead=int(len(yy)),events_lead=int(yy.sum()),**{k:float(v) for k,v in mt.items()})
def test_mask(cut,l):
	"""Test surveys of start year cut at lead l (lead 0 = observed DHW: every survey from cut)."""
	t=yr>=cut
	if PAST_ONLY_TEST=="init" and l>0:
		t&=tix-(l-1)>=(cut-1985)*12
	return t

#Reference: LOYO v2_mixed (main), k tuned at 30% (user 2026-11-20: not nested; was nested as 102)
P10=pd.read_parquet("model_outputs/v2_mixed/survey_prob.parquet").set_index("survey").reindex(S.survey)
P30=pd.read_parquet("model_outputs/v2_mixed/t30/survey_prob.parquet").set_index("survey").reindex(S.survey)
K10=pd.read_csv("model_outputs/v2_mixed/bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
K30=pd.read_csv("model_outputs/v2_mixed/t30/bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
kk=lambda K,l:K.reindex(list(zip(reg,np.full(n,l),yr))).values
main_yes={l:P30["p_" + str(l)].values>=kk(K30,l) for l in L}
main_s={l:P30["s_" + str(l)].values for l in L}
#Leave-out test (L5YO DHW, LOYO models and k at 30%)
P30L=pd.read_parquet("model_outputs/v2_mixed/l5yo/t30/survey_prob.parquet").set_index("survey").reindex(S.survey)
K30L=pd.read_csv("model_outputs/v2_mixed/l5yo/t30/bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
l5_ok={l:np.isfinite(P30L["p_" + str(l)].values) for l in L}
l5_yes={l:P30L["p_" + str(l)].values>=kk(K30L,l) for l in L}
l5_s={l:P30L["s_" + str(l)].values for l in L}
C10=pd.read_parquet("model_outputs/v2_mixed/clim_loyo_survey.parquet").set_index("survey").reindex(S.survey)
C30=pd.read_parquet("model_outputs/v2_mixed/t30/clim_loyo_survey.parquet").set_index("survey").reindex(S.survey)
main_cyes=C30.p_clim.values>=k_loyo(C30.p_clim.values,Y[30])
main_cs=C30.s_clim.values

BP=pd.read_csv("data/benchmark_bleaching_panel_v2.csv",low_memory=False)
BP=BP[BP.region.isin(PROV)]
VAR_P="Past-only mixed"
assert PAST_ONLY_TEST=="target","rolling design: survey year Y is out of sample for fit_2002-(Y-1) at every lead"
TY=[c for c in ROWS]                 #test years (fit of the year before available, surveys up to 2024)
VC=["LOYO mixed (main)","LOYO mixed clim"]
PY={l:np.zeros(n,bool) for l in L}
PP={t:{l:np.full(n,np.nan) for l in L} for t in THRS}      #fraction of realisations >= t (50% rule, user 2026-11-18)
PS={l:np.full(n,np.nan) for l in L}
CY,CS,CY50=np.zeros(n,bool),np.full(n,np.nan),np.zeros(n,bool)
models=[]
for Y0 in TY:
	IM=Impact("pastmix_" + str(Y0))
	models.append(dict(row=Y0,**{mm + "_form":IM.form[mm] for mm in PROV}))
	m=yr<=Y0                         #training (< Y0) and test (= Y0) surveys
	if not (yr==Y0).any():
		continue
	DHW=fit_dhw(Y0-1)
	p,s=realise(IM,DHW,m)
	pc,sc=clim(IM,m,Y0)
	tr,te,g=(yr<Y0)[m],(yr==Y0)[m],reg[m]
	k={t:{l:k_train(p[t][l],Y[t][m],g,tr) for l in L} for t in THRS}
	kc={t:k_train(pc[t],Y[t][m],g,tr) for t in THRS}
	sel=yr==Y0
	for l in L:
		PY[l][sel]=(p[30][l]>=k[30][l])[te]
		PS[l][sel]=s[l][te]
		for t in THRS:
			PP[t][l][sel]=p[t][l][te]
	CY[sel]=(pc[30]>=kc[30])[te]
	CY50[sel]=(pc[30]>=0.5)[te]                 #past-only climatology of the 50% rule (user 2026-11-20)
	CS[sel]=sc[te]
	print(Y0,":",int(Y[T][sel].sum()),"events of",int(sel.sum()),"surveys",flush=True)
M=pd.DataFrame(models).set_index("row")
M.reset_index().to_csv(OUT + "bleaching_rolling_models" + ".csv",index=False)
tested=np.isin(yr,TY)
pd.DataFrame(dict(survey=S.survey.values[tested],year=yr[tested],region=reg[tested],obs_heat_driven=obs_adj[tested],
	**{"yes_" + str(l):PY[l][tested] for l in L},**{"s_" + str(l):PS[l][tested] for l in L},
	**{"p" + str(t) + "_" + str(l):PP[t][l][tested] for t in THRS for l in L},yes_clim=CY[tested],yes50_clim=CY50[tested],
	s_clim=CS[tested])).to_parquet(OUT + "bleaching_rolling_surveys" + ".parquet",index=False)
rows=[]
for rk,sel in [("All",tested)]+[(str(Y0),yr==Y0) for Y0 in TY]:
	ev=int(Y[T][sel].sum())
	if rk=="All":
		tn=dict(train_n=int((BP.Date_Year<TY[0]).sum()),train_n_last=int((BP.Date_Year<TY[-1]).sum()))
	else:
		c=int(rk)
		tn=dict(train_n=int((BP.Date_Year<c).sum()),train_dhw4=int(((BP.Date_Year<c)&(BP.DHW>=4)).sum()),
			train_b30=int(((BP.Date_Year<c)&(BP.Percent_Bleached>=30)).sum()))
	base=dict(row=rk,design="rolling",n=int(sel.sum()),n_events=ev,sufficient=ev>=MIN_EV,**tn,
		event_provinces=";".join(r + ":" + str(int((Y[T]&sel&(reg==r)).sum())) for r in PROV if (Y[T]&sel&(reg==r)).any()))
	if ev<MIN_EV:
		rows.append(dict(base,variant="insufficient"))
		continue
	yy=Y[T][sel]
	for l in L:
		rows.append(dict(base,variant=VAR_P,lead=l,**scores(PY[l][sel],PS[l][sel],yy)))
		#50% rule (no tuning): >= 50% of realisations reach 30%; same score, so its ROC area is not repeated
		rows.append(dict(base,variant=VAR_P + " (50%)",lead=l,**dict(scores(PP[30][l][sel]>=0.5,PS[l][sel],yy),roc=np.nan)))
		rows.append(dict(base,variant=VC[0],lead=l,**scores(main_yes[l][sel],main_s[l][sel],yy)))
		ok=l5_ok[l][sel]
		rows.append(dict(base,variant="L5YO mixed",lead=l,**scores(l5_yes[l][sel][ok],l5_s[l][sel][ok],yy[ok])))
		rows.append(dict(base,variant="Past-only clim",lead=l,**scores(CY[sel],CS[sel],yy)))
		rows.append(dict(base,variant="Past-only clim (50%)",lead=l,**dict(scores(CY50[sel],CS[sel],yy),roc=np.nan)))
		rows.append(dict(base,variant=VC[1],lead=l,**scores(main_cyes[sel],main_cs[sel],yy)))
R=pd.DataFrame(rows)
R.to_csv(OUT + "bleaching_rolling" + ".csv",index=False)
print("Saved",OUT + "bleaching_rolling" + ".csv")
