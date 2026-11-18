import os
import sys
import glob
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from impact import Impact,drop_excluded,heat_driven_obs
from skillplots import leads,yesno_metrics
from coracle_utils import PAST_ONLY_TEST
from pastonly_plot import row_figure,latex_table,fmt

#Past-only ("no future data") bleaching skill with past-only forecast DHW (user 2026-11-18; extends 102 after, which used the
#main bias adjustment fitted on 2002-2025). For each start year Y0 with an expanding-window bias adjustment fit_2002-(Y0-1)
#(Andreas; frozen rule: one fit for every forecast of the row, 103's survey DHW): impact models fitted on surveys before Y0 with
#the form chosen by Delta BIC on those surveys (105, model_outputs/pastmix_<Y0>/; argument "linear": 101's linear past_<Y0>
#fits), k tuned on the surveys before Y0 with the forecast DHW of the same fit (per province and lead, frequency bias 1; 10% and
#30%, nested rule at 30% as the forecast product), past-only climatology (observed DHW at the survey location and calendar month
#in the years before Y0 other than the survey's own, as 102); scored on all surveys from Y0 to 2024 (expanding windows, rows
#overlap), pooled over the five forecast provinces, observed heat-driven bleaching >= 30% (heat_driven_obs, full-fit v2_mixed
#baseline = the main validation target). With PAST_ONLY_TEST "init" a survey enters the test at lead l only if its forecast was
#initialised from Y0-01 (survey month - (l - 1) >= Y0-01), so early-Y0 surveys drop out at long leads and every system and
#climatology is scored on each lead's sample. Reference: the leave-one-year-out v2_mixed validation (47 / 41, LOYO k) and its LOYO
#climatology on the same surveys. Rows with fewer than MIN_EV events (all leads) are not scored. No significance tests.
#Usage: python 106_bleaching_past_only.py [linear] [frozen] [plot] [rows=2017,2019,...]
#Rolling outputs: model_outputs/past_only/bleaching_rolling[_linear].csv (scores), bleaching_rolling_surveys[_linear].parquet (per-survey
#predictions), figs/hindcast_validation/v2_mixed/past_only_rolling_bleaching[_linear].png, tables/past_only_rolling_bleaching[_linear].{tex,pdf,jpg}
#Inputs: data/bleach_validation/expanding/survey_forecast_dhw_fit_2002-<end>.parquet (103, from the HPC), model_outputs/pastmix_*/
#Outputs: model_outputs/past_only/bleaching_expanding[_linear].csv, figs/hindcast_validation/v2_mixed/past_only_expanding_bleaching[_linear].png,
#tables/past_only_expanding_bleaching[_linear].{tex,pdf,jpg}

LINEAR="linear" in sys.argv[1:]
#Design (user 2026-11-18): "rolling" (default, MAIN: closest to the operational product) = every test year Y is forecast with the DHW of
#fit_2002-(Y-1), impact models fitted on surveys < Y (pastmix_<Y>), k and climatology from surveys / years < Y, scored on the surveys
#of Y only; skill pooled over all test years ("All": one contingency table / ROC over every test survey) and per year. Argument "frozen":
#the expanding windows (one fit and training set per start year, test on all surveys from it to 2024), outputs as before.
FROZEN="frozen" in sys.argv[1:]
PLOT_ONLY="plot" in sys.argv[1:]      #figure and table from the saved csv
SUF="_linear" if LINEAR else ""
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

#Reference: LOYO v2_mixed (main), nested k at 30% (as 102)
P10=pd.read_parquet("model_outputs/v2_mixed/survey_prob.parquet").set_index("survey").reindex(S.survey)
P30=pd.read_parquet("model_outputs/v2_mixed/t30/survey_prob.parquet").set_index("survey").reindex(S.survey)
K10=pd.read_csv("model_outputs/v2_mixed/bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
K30=pd.read_csv("model_outputs/v2_mixed/t30/bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
kk=lambda K,l:K.reindex(list(zip(reg,np.full(n,l),yr))).values
main_yes={l:(P30["p_" + str(l)].values>=kk(K30,l))&(P10["p_" + str(l)].values>=kk(K10,l)) for l in L}
main_s={l:P30["s_" + str(l)].values for l in L}
C10=pd.read_parquet("model_outputs/v2_mixed/clim_loyo_survey.parquet").set_index("survey").reindex(S.survey)
C30=pd.read_parquet("model_outputs/v2_mixed/t30/clim_loyo_survey.parquet").set_index("survey").reindex(S.survey)
main_cyes=(C30.p_clim.values>=k_loyo(C30.p_clim.values,Y[30]))&(C10.p_clim.values>=k_loyo(C10.p_clim.values,Y[10]))
main_cs=C30.s_clim.values

BP=pd.read_csv("data/benchmark_bleaching_panel_v2.csv",low_memory=False)
BP=BP[BP.region.isin(PROV)]
VAR_P="Past-only " + ("linear" if LINEAR else "mixed")
if not FROZEN:
	assert PAST_ONLY_TEST=="target","rolling design: survey year Y is out of sample for fit_2002-(Y-1) at every lead"
	TY=[c for c in ROWS]                 #test years (fit of the year before available, surveys up to 2024)
	ab={"Caribbean":"TA","GBR":"GBR","NW_Pacific":"NWP","Coral_Triangle":"CT","Western_Indian_Ocean":"WIO"}
	VC=["LOYO mixed (main)","LOYO mixed clim"]
	if PLOT_ONLY:
		R=pd.read_csv(OUT + "bleaching_rolling" + SUF + ".csv",dtype={"row":str})
		M=pd.read_csv(OUT + "bleaching_rolling_models" + SUF + ".csv").set_index("row")
	else:
		PY={l:np.zeros(n,bool) for l in L}
		PP={t:{l:np.full(n,np.nan) for l in L} for t in THRS}      #fraction of realisations >= t (50% rule, user 2026-11-18)
		PS={l:np.full(n,np.nan) for l in L}
		CY,CS=np.zeros(n,bool),np.full(n,np.nan)
		models=[]
		for Y0 in TY:
			IM=Impact(("past_" if LINEAR else "pastmix_") + str(Y0))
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
				PY[l][sel]=((p[30][l]>=k[30][l])&(p[10][l]>=k[10][l]))[te]
				PS[l][sel]=s[l][te]
				for t in THRS:
					PP[t][l][sel]=p[t][l][te]
			CY[sel]=((pc[30]>=kc[30])&(pc[10]>=kc[10]))[te]
			CS[sel]=sc[te]
			print(Y0,":",int(Y[T][sel].sum()),"events of",int(sel.sum()),"surveys",flush=True)
		M=pd.DataFrame(models).set_index("row")
		M.reset_index().to_csv(OUT + "bleaching_rolling_models" + SUF + ".csv",index=False)
		tested=np.isin(yr,TY)
		pd.DataFrame(dict(survey=S.survey.values[tested],year=yr[tested],region=reg[tested],obs_heat_driven=obs_adj[tested],
			**{"yes_" + str(l):PY[l][tested] for l in L},**{"s_" + str(l):PS[l][tested] for l in L},
			**{"p" + str(t) + "_" + str(l):PP[t][l][tested] for t in THRS for l in L},yes_clim=CY[tested],
			s_clim=CS[tested])).to_parquet(OUT + "bleaching_rolling_surveys" + SUF + ".parquet",index=False)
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
				rows.append(dict(base,variant="Past-only clim",lead=l,**scores(CY[sel],CS[sel],yy)))
				rows.append(dict(base,variant=VC[1],lead=l,**scores(main_cyes[sel],main_cs[sel],yy)))
		R=pd.DataFrame(rows)
		R.to_csv(OUT + "bleaching_rolling" + SUF + ".csv",index=False)
		print("Saved",OUT + "bleaching_rolling" + SUF + ".csv")
		r=R[R.lead.isin([1,4,7])&R.variant.isin([VAR_P,VC[0]])]
		print(r.pivot_table(index="row",columns=["variant","lead"],values="sedi").round(2).to_string())
	#Figure: pooled row first, then the years with enough events
	FY=["All"]+[str(c) for c in TY if str(c) in set(R[R.sufficient.astype(bool)].row)]
	FY=[c for c in FY if c in set(R[R.sufficient.astype(bool)].row)]
	VAR=[(VAR_P,"Past-only clim","#d62828","Past-only, tuned k (DHW, impact model, k up to the year before)"),
		(VAR_P + " (50%)",None,"#f4a261","Past-only, 50% rule"),
		(VC[0],VC[1],"0.15","Leave-one-year-out (main), tuned k")]
	def label(c):
		b=R[R.row==c].iloc[0]
		test="Test: " + format(int(b.n),",") + "\n  (" + format(int(b.n_events),",") + " ≥ 30%)"
		if c=="All":
			return (str(TY[0]) + "–" + str(TY[-1]),"All test years\nTrain: " + format(int(b.train_n),",") + "–\n  " + format(int(b.train_n_last),",") + "\n" + test)
		return (c,"Train: " + format(int(b.train_n),",") + "\n  (" + format(int(b.train_dhw4),",") + " DHW ≥ 4)\n" + test)
	row_figure(R,FY,VAR,list(range(8)),label,"figs/hindcast_validation/v2_mixed/past_only_rolling_bleaching" + SUF + ".png",
		xticklabels=["Obs." if x==0 else str(x) for x in range(8)])
	body=[]
	for rk in ["All"]+[str(c) for c in TY]:
		d0=R[R.row==rk]
		b=d0.iloc[0]
		if rk=="All":
			head=[str(TY[0]) + "--" + str(TY[-1]),"rolling",format(int(b.train_n),",") + "--" + format(int(b.train_n_last),","),"","",
				format(int(b.n),","),str(int(b.n_events)),"rolling"]
		else:
			forms=" ".join(ab[mm] + ("$^s$" if M.loc[int(rk),mm + "_form"]=="sigmoid" else "") for mm in PROV)
			head=[rk,"2002--" + str(int(rk)-1),format(int(b.train_n),","),format(int(b.train_dhw4),","),format(int(b.train_b30),","),
				format(int(b.n),","),str(int(b.n_events)),forms]
		if not b.sufficient:
			body.append(" & ".join(head+["\\multicolumn{8}{l}{fewer than " + str(MIN_EV) + " events: in the pooled row only}"]) + " \\\\")
			continue
		cells=[]
		for v,vc in [(VAR_P,"Past-only clim"),(VC[0],VC[1])]:
			d=d0[d0.variant==v].copy()
			d["lead"]=d.lead.astype(int)
			c=d0[d0.variant==vc].copy()
			c["lead"]=c.lead.astype(int)
			cells+=[fmt(d.set_index("lead").sedi.get(l)) for l in [1,4,7]]+[fmt(c.set_index("lead").sedi.get(1))]
		body.append(" & ".join(head+cells) + " \\\\")
		if rk=="All":
			body.append("\\hline")
	caption=("``No future data'' bleaching skill, rolling design: every year is forecast with the forecast DHW of the expanding-window "
		"bias adjustment fitted on CoralTemp 2002 to the year before, coral reef province impact models " + ("(linear) " if LINEAR else "(sigmoid or linear by $\\Delta$BIC on the training surveys; $^s$ = sigmoid) ")
		+ "fitted and the yes/no k tuned on the surveys of earlier years only, and a climatology of earlier years; scored on that year's "
		"surveys (five forecast provinces pooled; heat-driven bleaching $\\geq$ 30\\%, nested k rule) and pooled over all test years "
		"(first row), against the leave-one-year-out v2\\_mixed validation on the same surveys. SEDI at leads 1, 4 and 7 and of each "
		"system's climatology. Training: surveys of the fitting sample before the year (five provinces), those at DHW $\\geq$ 4 and with "
		"$\\geq$ 30\\% bleached (total); test events: heat-driven bleaching $\\geq$ 30\\%. Years with fewer than " + str(MIN_EV)
		+ " events are scored only in the pooled row.")
	latex_table("tables/past_only_rolling_bleaching" + SUF,caption,"rlrrrrrlrrrrrrrr",
		r""" & & \multicolumn{3}{c}{Training (years before)} & \multicolumn{2}{c}{Test} & & \multicolumn{4}{c}{""" + VAR_P + r"""} & \multicolumn{4}{c}{Leave-one-year-out v2\_mixed} \\
Year & DHW fit & Surveys & DHW $\geq$ 4 & $\geq$ 30\% & Surveys & Events & Models & L1 & L4 & L7 & Clim. & L1 & L4 & L7 & Clim. \\""",body)
	sys.exit(0)
if PLOT_ONLY:
	R=pd.read_csv(OUT + "bleaching_expanding" + SUF + ".csv")
	slopes=pd.read_csv(OUT + "bleaching_expanding_models" + SUF + ".csv").to_dict("records")
else:
	rows,slopes=[],[]
	for cut in ROWS:
		test=yr>=cut
		ev=int(Y[T][test].sum())
		base=dict(row=cut,fit="2002-" + str(cut-1),test_rule=PAST_ONLY_TEST,n=int(test.sum()),n_events=ev,sufficient=ev>=MIN_EV,
			train_n=int((BP.Date_Year<cut).sum()),train_dhw4=int(((BP.Date_Year<cut)&(BP.DHW>=4)).sum()),
			train_b30=int(((BP.Date_Year<cut)&(BP.Percent_Bleached>=30)).sum()),
			event_provinces=";".join(r + ":" + str(int((Y[T]&test&(reg==r)).sum())) for r in PROV if (Y[T]&test&(reg==r)).any()))
		IM=Impact(("past_" if LINEAR else "pastmix_") + str(cut))
		slopes.append(dict(row=cut,**{m + "_form":IM.form[m] for m in PROV},**{m + "_f8":float(IM.bleach(np.array([8.0]),np.array([m]))[0]) for m in PROV}))
		if ev<MIN_EV:
			rows.append(dict(base,variant="insufficient"))
			print(cut,": insufficient data,",ev,"events",flush=True)
			continue
		DHW=fit_dhw(cut-1)
		m=np.ones(n,bool)                    #training (< cut) and test (>= cut) surveys
		p,s=realise(IM,DHW,m)
		pc,sc=clim(IM,m,cut)
		tr=yr<cut
		k={t:{l:k_train(p[t][l],Y[t],reg,tr) for l in L} for t in THRS}
		kc={t:k_train(pc[t],Y[t],reg,tr) for t in THRS}
		yesc=(pc[30]>=kc[30])&(pc[10]>=kc[10])
		for l in L:
			te=test_mask(cut,l)
			yy=Y[T][te]
			yes=(p[30][l]>=k[30][l])&(p[10][l]>=k[10][l])
			rows.append(dict(base,variant=VAR_P,lead=l,**scores(yes[te],s[l][te],yy)))
			rows.append(dict(base,variant="LOYO mixed (main)",lead=l,**scores(main_yes[l][te],main_s[l][te],yy)))
			rows.append(dict(base,variant="Past-only clim",lead=l,**scores(yesc[te],sc[te],yy)))
			rows.append(dict(base,variant="LOYO mixed clim",lead=l,**scores(main_cyes[te],main_cs[te],yy)))
		r=pd.DataFrame(rows)
		r=r[(r.row==cut)&(r.lead.isin([1,4,7]))]
		print(cut,":",ev,"events; SEDI leads 1/4/7 past-only",r[r.variant==VAR_P].sedi.round(2).tolist(),
			"main",r[r.variant=="LOYO mixed (main)"].sedi.round(2).tolist(),flush=True)
	R=pd.DataFrame(rows)
	R.to_csv(OUT + "bleaching_expanding" + SUF + ".csv",index=False)
	pd.DataFrame(slopes).to_csv(OUT + "bleaching_expanding_models" + SUF + ".csv",index=False)
	print("Saved",OUT + "bleaching_expanding" + SUF + ".csv")

#### Figure (layout of 102 after) and table ####
FY=[c for c in ROWS if R[R.row==c].sufficient.iloc[0]]
VAR=[(VAR_P,"Past-only clim","#d62828","Past-only (DHW, impact model, k from earlier years)"),
	("LOYO mixed (main)","LOYO mixed clim","0.15","Leave-one-year-out (main)")]
def label(c):
	b=R[R.row==c].iloc[0]
	return (str(c) + ("–" + str(YEND) if c<YEND else ""),"Train: " + format(int(b.train_n),",") + "\n  (" + format(int(b.train_dhw4),",") + " DHW ≥ 4)\nTest: "
		+ format(int(b.n),",") + "\n  (" + format(int(b.n_events),",") + " ≥ 30%)")
#Lead points with fewer than MIN_EV events in that lead's test sample are blanked (PAST_ONLY_TEST "init": e.g. 2024 at long leads)
RF=R.copy()
RF.loc[RF.events_lead<MIN_EV,["roc","sedi","hit_rate","false_alarm_rate","false_alarm_ratio","freq_bias"]]=np.nan
if FY:
	row_figure(RF,FY,VAR,list(range(8)),label,"figs/hindcast_validation/v2_mixed/past_only_expanding_bleaching" + SUF + ".png",
		xticklabels=["Obs." if x==0 else str(x) for x in range(8)])
SL=pd.DataFrame(slopes).set_index("row")
ab={"Caribbean":"TA","GBR":"GBR","NW_Pacific":"NWP","Coral_Triangle":"CT","Western_Indian_Ocean":"WIO"}
body=[]
for cut in ROWS:
	d0=R[R.row==cut]
	b=d0.iloc[0]
	forms=" ".join(ab[m] + ("$^s$" if SL.loc[cut,m + "_form"]=="sigmoid" else "") for m in PROV)
	tr=[format(int(b.train_n),","),format(int(b.train_dhw4),","),format(int(b.train_b30),",")]
	head=[str(cut) + "--" + str(YEND),"2002--" + str(cut-1)]+tr+[format(int(b.n),","),str(int(b.n_events)),forms]
	if not b.sufficient:
		body.append(" & ".join(head+["\\multicolumn{8}{l}{insufficient data}"]) + " \\\\")
		continue
	cells=[]
	for v,vc in [(VAR_P,"Past-only clim"),("LOYO mixed (main)","LOYO mixed clim")]:
		d=d0[d0.variant==v].copy()
		d["lead"]=d.lead.astype(int)
		d=d.set_index("lead")
		c=d0[d0.variant==vc].copy()
		c["lead"]=c.lead.astype(int)
		cells+=[fmt(d.sedi.get(l)) for l in [1,4,7]]+[fmt(c.set_index("lead").sedi.get(1))]
	body.append(" & ".join(head+cells) + " \\\\")
caption=("``No future data'' bleaching skill with past-only forecast DHW: for each start year, the forecast DHW of the expanding-window "
	"bias adjustment fitted on 2002 to the year before, coral reef province impact models " + ("(linear) " if LINEAR else "(sigmoid or linear by $\\Delta$BIC on the training surveys; $^s$ = sigmoid) ")
	+ "fitted and the yes/no k tuned only on surveys of earlier years, scored on all surveys from that year to " + str(YEND)
	+ " (expanding windows: rows overlap; five forecast provinces pooled; heat-driven bleaching $\\geq$ 30\\%, nested k rule"
	+ ("; at lead $l$ only forecasts initialised from January of the start year" if PAST_ONLY_TEST=="init" else "")
	+ "), against the leave-one-year-out v2\\_mixed validation on the same surveys. SEDI at leads 1, 4 and 7 and of each system's "
	"climatology (lead-1 sample; past-only: earlier years only). Training: surveys of the fitting sample before the start year (five "
	"provinces), those at DHW $\\geq$ 4 and with $\\geq$ 30\\% bleached (total); test events: heat-driven bleaching $\\geq$ 30\\%. "
	"Rows with fewer than " + str(MIN_EV) + " events are not scored.")
latex_table("tables/past_only_expanding_bleaching" + SUF,caption,"rlrrrrrlrrrrrrrr",
	r""" & & \multicolumn{3}{c}{Training (years before)} & \multicolumn{2}{c}{Test} & & \multicolumn{4}{c}{""" + VAR_P + r"""} & \multicolumn{4}{c}{Leave-one-year-out v2\_mixed} \\
Start & DHW fit & Surveys & DHW $\geq$ 4 & $\geq$ 30\% & Surveys & Events & Models & L1 & L4 & L7 & Clim. & L1 & L4 & L7 & Clim. \\""",body)
