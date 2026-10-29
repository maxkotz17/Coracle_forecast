import numpy as np
import pandas as pd
import sys
import os
#Optional argument: impact-model specification of 53 (v2_mixed / v2_linear; impact.py): v2 survey sample (26 v2),
#regional models and their own LOYO fixed effects (53, model_outputs/<spec>/fixed_effects.csv.gz; per survey the fit of
#its region's model without its year, the full fit where that year is not in the model's data), outputs in
#model_outputs/<spec>/ (+ survey_baselines.csv, used by 47 <spec>) and figs/hindcast_validation/<spec>/. Sigmoid models:
#the fixed effects belong to f(DHW) itself, so the baseline of the zero-baseline prediction f(DHW) - f(0) is FE + f(0).
SPEC=sys.argv[1] if len(sys.argv)>1 else None
OUT="model_outputs/" + (SPEC + "/" if SPEC else "")
FIG="figs/hindcast_validation/" + (SPEC + "/" if SPEC else "")
os.makedirs(FIG,exist_ok=True)
VTAG="v2" if SPEC else "allpop"
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skillplots import leads,yesno_metrics,regions as fig_regions,rlab
apply_figstyle()

#EXPLORATORY: non-zero bleaching baselines from the impact model's fixed effects, to correct the under-calling of the
#yes/no bleaching forecast without tuning the member-agreement level (cf. 41).
#Prediction per realisation (as 41/19: 1000 realisations = hindcast member x coefficient draw):
#   bleaching = slope(|lat|) x DHW + baseline, clipped at 0; "yes" when >= 50% of realisations predict >= 10%
#Baselines, all from the leave-one-year-out fit without the survey's own year (43), with the year effect replaced by
#the mean over the training years ("an average year"). Individual FE levels are not identified, so baselines are
#built from identified sums (sites are nested in ecoregions):
# - ecoregion baseline (applicable at all reef locations): mean site effect of the ecoregion + ecoregion x month effect
#   + mean year effect; fallbacks where the ecoregion-month was not surveyed: ecoregion mean over months, then
#   realm x month mean, then global mean (of the combined baseline)
# - own-site baseline (upper bound, surveyed sites only): the site's own effect instead of the ecoregion mean
#   (ecoregion baseline where the site has no effect in the training fit)
#Rules compared (LOYO coefficients throughout): zero baseline 50% (current products), zero baseline tuned k (41),
#ecoregion baseline 50%, own-site baseline 50%, ecoregion baseline tuned k (frequency bias 1, LOYO; diagnostic).
#Scores as 41 (year-resampled) plus ROC area of the ensemble-mean score. Writes only new files:
#model_outputs/baseline_bleaching_*.csv, figs/hindcast_validation/baseline_bleaching.png. Run locally after 37 and 43.

N_REAL=1000
thr=10
nboot=500
rng=np.random.default_rng(1)
D="data/bleach_validation/"
CORACLE="/home/mkotz/Documents/projects/Coracle/bleaching_data_final/"

#### Survey sample, member DHW and realisations (identical to 41: same sample, seed and draw order) ####
S=pd.read_csv(D + "surveys_" + VTAG + ".csv",low_memory=False).merge(pd.read_csv(D + "survey_clim_dhw" + ("_v2" if SPEC else "") + ".csv"),on="survey")
if SPEC:
	from impact import drop_excluded
	S=drop_excluded(S)  #targeted exclusions of 65 (v2 sample only)
F=pd.read_parquet(D + "survey_forecast_dhw_" + VTAG + ".parquet")
Fm=F.pivot_table(index="survey",columns=["lead_month","member"],values="dhw")
S=S[S.survey.isin(Fm.dropna().index)&S.obs_cell.notna()&S.clim_dhw.notna()].reset_index(drop=True)
Fm=Fm.loc[S.survey]
nmem=25
DHW={l:Fm[l].values for l in leads}
DHW[0]=S.obs_cell.values[:,None]
DHW[-1]=S.clim_dhw.values[:,None]
y=(S.Percent_Bleached>=thr).values
t=pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M")
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
elnino=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")) for a,b in windows],axis=0)
strata={"All":np.ones(len(S),bool),"El Nino":elnino,"non-El Nino":~elnino}
L=pd.read_csv("model_outputs/global_linear_lat_coefs_loyo.csv").set_index("Date_Year")
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
eps=rng.multivariate_normal(np.zeros(2),vcov,size=N_REAL)
b0=S.Date_Year.map(L.b_DHW).values
b1=S.Date_Year.map(L.b_DHW_abs_lat).values
alat=S.Latitude_Degrees.abs().values
slope_central=b0+b1*alat
slope_real=(b0[:,None]+eps[None,:,0])+(b1[:,None]+eps[None,:,1])*alat[:,None]
pred_real=lambda dhw:slope_real*dhw
pred_central=lambda dhw:slope_central[:,None]*dhw
if SPEC:
	from impact import Impact
	IM=Impact(SPEC)
	models=IM.model_of(S.coord_id.values)
	eps_m=IM.draws(N_REAL,rng)
	pred_real=lambda dhw:IM.bleach(np.broadcast_to(dhw,(len(S),N_REAL)),models,years=S.Date_Year.values,eps=eps_m)
	pred_central=lambda dhw:IM.bleach(dhw,models,years=S.Date_Year.values)
member_idx=np.arange(N_REAL)%nmem

#### Baselines from the LOYO fixed effects ####
if SPEC is None:
	FE=pd.read_csv("model_outputs/fixed_effects_loyo.csv.gz",dtype={"held_out":str,"level":str})
	P=pd.read_csv(CORACLE + "Final_Panel_Data_allDHW_01July.csv",low_memory=False,usecols=["Site_ID","Ecoregion_Name"])
	site_eco=P.dropna().drop_duplicates("Site_ID").assign(Site_ID=lambda d:d.Site_ID.astype(int)).set_index("Site_ID").Ecoregion_Name
	realm=pd.read_csv("model_outputs/ecoregion_realm.csv").drop_duplicates("Ecoregion_Name").set_index("Ecoregion_Name").Realm_Name
	groups=[(sel,g) for h,g in FE[FE.held_out!="full"].groupby("held_out") for sel in [(S.Date_Year==int(h)).values]]
else:
	FE=pd.read_csv(OUT + "fixed_effects.csv.gz",dtype={"held_out":str,"level":str})
	site_eco=S.dropna(subset=["Ecoregion_Name"]).drop_duplicates("Site_ID").assign(Site_ID=lambda d:d.Site_ID.round().astype(int)).set_index("Site_ID").Ecoregion_Name
	realm=S.drop_duplicates("Ecoregion_Name").set_index("Ecoregion_Name").Realm_Name
	held=np.array([str(yr) if (m,str(yr)) in set(zip(FE.model,FE.held_out)) else "full" for m,yr in zip(models,S.Date_Year)])
	groups=[(((models==m)&(held==h)),g) for (m,h),g in FE.groupby(["model","held_out"])]
site_int=S.Site_ID.round().astype("Int64")
B_eco=np.full(len(S),np.nan)
B_own=np.full(len(S),np.nan)
source=np.empty(len(S),dtype=object)
for sel,g in groups:
	if not sel.any():
		continue
	site=g[g.fe=="Site_ID"].set_index(g[g.fe=="Site_ID"].level.astype(float).astype(int)).value
	ybar=g[g.fe=="Date_Year"].value.mean()
	em=g[g.fe=="Ecoregion_Name^Date_Month"].copy()
	em[["eco","month"]]=em.level.str.rsplit("_",n=1,expand=True)
	em["month"]=em.month.astype(int)
	#Combined (identified) baseline per ecoregion-month: mean site effect of the ecoregion + ecoregion-month + mean year
	site_mean=site.groupby(site.index.map(site_eco)).mean()
	em["B"]=em.eco.map(site_mean)+em.value+ybar
	em=em.dropna(subset=["B"])
	em["realm"]=em.eco.map(realm)
	Bem=em.set_index(["eco","month"]).B
	Be=em.groupby("eco").B.mean()
	Brm=em.groupby(["realm","month"]).B.mean()
	Bg=em.B.mean()
	Ss=S[sel]
	k_em=list(zip(Ss.Ecoregion_Name,Ss.Date_Month))
	v=Bem.reindex(k_em).values
	src=np.where(~np.isnan(v),"ecoregion-month","")
	v2=Be.reindex(Ss.Ecoregion_Name).values
	src=np.where((src=="")&~np.isnan(v2),"ecoregion",src)
	v=np.where(np.isnan(v),v2,v)
	v3=Brm.reindex(list(zip(Ss.Realm_Name,Ss.Date_Month))).values
	src=np.where((src=="")&~np.isnan(v3),"realm-month",src)
	v=np.where(np.isnan(v),v3,v)
	src=np.where(src=="","global",src)
	v=np.where(np.isnan(v),Bg,v)
	B_eco[sel]=v
	source[sel]=src
	#Own site: site effect + ecoregion-month effect + mean year (where both exist in the training fit)
	own=site.reindex(site_int[sel].astype(float).values).values+em.set_index(["eco","month"]).value.reindex(k_em).values+ybar
	B_own[sel]=np.where(np.isnan(own),v,own)
if SPEC:
	#Sigmoid: the fixed effects belong to f(DHW); zero-baseline predictions are f(DHW) - f(0), so baseline = FE + f(0)
	sig=np.array([IM.form[m]=="sigmoid" for m in models])
	A=np.array([IM.params(m,[yr])[0][0] if IM.form[m]=="sigmoid" else 0 for m,yr in zip(models,S.Date_Year)])
	x0=np.array([IM.params(m,[yr])[0][1] if IM.form[m]=="sigmoid" else 0 for m,yr in zip(models,S.Date_Year)])
	s_=np.array([IM.params(m,[yr])[0][2] if IM.form[m]=="sigmoid" else 1 for m,yr in zip(models,S.Date_Year)])
	f0=np.where(sig,A/(1+np.exp(x0/s_)),0)
	B_eco=B_eco+f0
	B_own=B_own+f0
	pd.DataFrame(dict(survey=S.survey,model=models,B_eco=B_eco,B_own=B_own,source=source)).to_csv(OUT + "survey_baselines.csv",index=False)
src_counts=pd.Series(source).value_counts()
print("Ecoregion baseline source:",src_counts.to_dict())
print("Own-site baseline available for",int((B_own!=B_eco).sum()),"of",len(S),"surveys")
print("Baseline (ecoregion) mean / median:",round(np.nanmean(B_eco),2),round(np.nanmedian(B_eco),2))

#### Realisation fractions and ensemble-mean scores ####
baselines={"Zero":np.zeros(len(S)),"Ecoregion":B_eco,"Own site":B_own}
frac,emean={},{}
for b,Bv in baselines.items():
	for l in [0]+list(leads):
		dhw=DHW[l][:,member_idx] if l>0 else DHW[0]
		frac[(b,l)]=(np.clip(pred_real(dhw)+Bv[:,None],0,None)>=thr).mean(1)
	for l in [-1,0]+list(leads):
		emean[(b,l)]=np.clip(pred_central(DHW[l])+Bv[:,None],0,None).mean(1)

kgrid=np.round(np.arange(0.01,1.0001,0.01),2)
years=np.sort(S.Date_Year.unique())
def tuned_yes(f):
	"""LOYO choice of k (frequency bias closest to 1 on the other years), applied to the held-out year."""
	yt=np.zeros(len(S),bool)
	ks=[]
	for yr in years:
		tr=S.Date_Year.values!=yr
		fb=np.array([(f[tr]>=k).sum() for k in kgrid])/y[tr].sum()
		k=kgrid[np.argmin(np.abs(fb-1))]
		yt[~tr]=f[~tr]>=k
		ks.append(k)
	return yt,np.mean(ks)
rules,ktab={},[]
for l in [0]+list(leads):
	rules[("Zero baseline, 50%",l)]=frac[("Zero",l)]>=0.5
	rules[("Ecoregion baseline, 50%",l)]=frac[("Ecoregion",l)]>=0.5
	rules[("Own-site baseline, 50%",l)]=frac[("Own site",l)]>=0.5
	for b,name in [("Zero","Zero baseline, tuned k"),("Ecoregion","Ecoregion baseline, tuned k")]:
		rules[(name,l)],k=tuned_yes(frac[(b,l)])
		ktab.append(dict(baseline=b,lead=l,mean_k=k))
ktab=pd.DataFrame(ktab)
print("Mean LOYO-tuned k (frequency bias 1)")
print(ktab.pivot(index="baseline",columns="lead",values="mean_k").round(3).to_string())

#### Scores, year-resampled ####
uyears,year_idx=np.unique(S.Date_Year.values,return_inverse=True)
Wy=np.stack([np.bincount(rng.integers(0,len(uyears),len(uyears)),minlength=len(uyears)) for i in range(nboot)]).astype(float)
def auc_fast(score,yy,w):
	u,inv=np.unique(score,return_inverse=True)
	p=np.bincount(inv,weights=w*yy,minlength=len(u))
	n=np.bincount(inv,weights=w*(~yy),minlength=len(u))
	return (p*(np.cumsum(n)-n+0.5*n)).sum()/(p.sum()*n.sum())
rows=[]
for (rule,l),p in rules.items():
	for k,sel in strata.items():
		yy=y[sel]
		cats=np.stack([p[sel]&yy,~p[sel]&yy,p[sel]&~yy,~p[sel]&~yy],axis=1).astype(float)
		C=np.zeros((len(uyears),4))
		np.add.at(C,year_idx[sel],cats)
		point=yesno_metrics(*C.sum(0))
		Cb=Wy@C
		boot=yesno_metrics(Cb[:,0],Cb[:,1],Cb[:,2],Cb[:,3])
		for name,v in point.items():
			rows.append(dict(rule=rule,lead=l,stratum=k,metric=name,value=float(v),lo=np.nanquantile(boot[name],0.025),
				hi=np.nanquantile(boot[name],0.975),n_yes=int(p[sel].sum())))
#ROC area of the ensemble-mean score per baseline (tuning does not change it), with the paired difference to the
#climatological score (lead -1: climatological DHW with the same baseline)
for b in baselines:
	for k,sel in strata.items():
		yy=y[sel]
		bt={l:np.array([auc_fast(emean[(b,l)][sel],yy,Wy[i][year_idx[sel]]) for i in range(nboot)]) for l in [-1,0]+list(leads)}
		for l in [-1,0]+list(leads):
			d=bt[l]-bt[-1]
			rows.append(dict(rule=b + " baseline",lead=l,stratum=k,metric="roc",value=auc_fast(emean[(b,l)][sel],yy,np.ones(sel.sum())),
				lo=np.nanquantile(bt[l],0.025),hi=np.nanquantile(bt[l],0.975),
				diff_lo=np.nanquantile(d,0.025) if l>-1 else np.nan,diff_hi=np.nanquantile(d,0.975) if l>-1 else np.nan))
Q=pd.DataFrame(rows)
Q.to_csv(OUT + "baseline_bleaching_scores.csv",index=False)
ktab.to_csv(OUT + "baseline_bleaching_k.csv",index=False)
pd.set_option("display.width",250)
print(Q[Q.lead.isin([0,1,4,7])&Q.metric.isin(["freq_bias","hit_rate","false_alarm_ratio","sedi","roc"])&Q.stratum.isin(["All","El Nino"])].pivot_table(
	index=["stratum","metric","rule"],columns="lead",values="value").round(3).to_string())

#### Frequency bias per region (Fig. 1e regions) ####
S=S.merge(pd.read_csv("data/location_regions.csv")[["coord_id","region"]],on="coord_id",how="left")
rb=[]
for (rule,l),p in rules.items():
	if l not in [1,4,7]:
		continue
	for r in fig_regions:
		sel=(S.region==r).values
		rb.append(dict(rule=rule,lead=l,region=rlab[r],freq_bias=p[sel].sum()/y[sel].sum(),hit_rate=(p&y)[sel].sum()/y[sel].sum()))
rb=pd.DataFrame(rb)
rb.to_csv(OUT + "baseline_bleaching_by_region.csv",index=False)
print("Frequency bias per region, lead 4")
print(rb[rb.lead==4].pivot(index="region",columns="rule",values="freq_bias").round(2).to_string())

#### Figure: rows all / El Nino surveys; columns ROC area, SEDI, hit rate, false alarm rate, false alarm ratio, frequency bias ####
rcol={"Zero baseline, 50%":"#6250d6","Zero baseline, tuned k":"#eb6834","Ecoregion baseline, 50%":"#1baf7a",
	"Own-site baseline, 50%":"#2a78d6","Ecoregion baseline, tuned k":"0.55"}
roc_col={"Zero baseline":"#6250d6","Ecoregion baseline":"#1baf7a","Own site baseline":"#2a78d6"}
metrics=[("roc","ROC area",0.5),("sedi","SEDI",0),("hit_rate","Hit rate",None),("false_alarm_rate","False alarm rate",None),("false_alarm_ratio","False alarm ratio",None),
	("freq_bias","Frequency bias",1)]
fig,axs=plt.subplots(2,6,figsize=(WIDTH*6/5,4.4))
for r,st in enumerate(["All","El Nino"]):
	for j,(m,lab,ref) in enumerate(metrics):
		ax=axs[r,j]
		names=list(roc_col) if m=="roc" else list(rcol)
		cols=roc_col if m=="roc" else rcol
		for i,rule in enumerate(names):
			d=Q[(Q.rule==rule)&(Q.stratum==st)&(Q.metric==m)&(Q.lead>=0)].sort_values("lead")
			x=np.where(d.lead==0,-0.6,d.lead)+(i-(len(names)-1)/2)*0.1
			ax.errorbar(x,d.value,yerr=[d.value-d.lo,d.hi-d.value],fmt="o-",color=cols[rule],ms=2.2,lw=0.9,elinewidth=0.6,label=rule)
			if m=="roc":
				c=Q[(Q.rule==rule)&(Q.stratum==st)&(Q.metric=="roc")&(Q.lead==-1)].value.iloc[0]
				ax.axhline(c,color=cols[rule],lw=0.7,ls="--",zorder=0)
		if ref is not None:
			ax.axhline(ref,color="0.6",lw=0.6,ls=":")
		ax.axvline(0.2,color="0.85",lw=0.6)
		ax.set_xticks([-0.6]+list(leads))
		ax.set_xticklabels(["Obs."]+[str(l) for l in leads])
		ax.set_xlabel("Forecast lead month")
		ax.set_ylabel(lab)
	axs[r,0].set_ylim(0.45,0.85)
	axs[r,1].set_ylim(-0.1,1)
	axs[r,2].set_ylim(0,1)
	axs[r,3].set_ylim(0,1)
	axs[r,4].set_ylim(0,1)
	axs[r,5].set_ylim(0,2)
	axs[r,0].text(-0.62,0.5,"All surveys" if st=="All" else "El Niño",transform=axs[r,0].transAxes,rotation=90,va="center",
		ha="center",fontsize=7,fontweight="bold")
for i,ax in enumerate(axs.ravel()):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.tick_params(labelsize=6)
	ax.xaxis.label.set_size(6)
	ax.text(-0.02,1.04,"abcdefghijkl"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h,l=axs[0,1].get_legend_handles_labels()
fig.legend(h,l,loc="upper center",ncol=3,frameon=False,fontsize=6.5)
fig.tight_layout(rect=(0.035,0,1,0.91),w_pad=0.5)
fig.savefig(FIG + "baseline_bleaching.png",dpi=300)
print("Saved figs/hindcast_validation/baseline_bleaching.png")
