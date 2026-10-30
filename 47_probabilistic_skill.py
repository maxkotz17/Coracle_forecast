import glob
import numpy as np
import pandas as pd
import sys
import os
#Optional argument: impact-model specification of 53 (v2_mixed / v2_linear; impact.py): v2 survey sample (26 v2),
#regional models (LOYO parameters + full-fit covariance draws), outputs in model_outputs/<spec>/ and
#figs/hindcast_validation/<spec>/. Without it: coracle_v1 (global model, Coracle sample), outputs as before.
SPEC=sys.argv[1] if len(sys.argv)>1 else None
OUT="model_outputs/" + (SPEC + "/" if SPEC else "")
FIG="figs/hindcast_validation/" + (SPEC + "/" if SPEC else "")
os.makedirs(FIG,exist_ok=True)
VTAG="v2" if SPEC else "allpop"
#Optional argument "t20" (after the spec): bleaching threshold 20% instead of 10%; outputs in <spec>/t20/ subfolders
from impact import threshold_arg
THR_ARG,TSUB=threshold_arg(sys.argv[2:])
T20=THR_ARG!=10   #(name kept) True for any non-default threshold "t<N>"
if T20:
	OUT+=TSUB
	FIG+=TSUB
	os.makedirs(OUT,exist_ok=True)
	os.makedirs(FIG,exist_ok=True)
from coracle_utils import hindcast_only
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skillplots import leads,xo,yesno_metrics,bleach_regions as regions
apply_figstyle()

#EXPLORATORY: probabilistic verification that uses the whole ensemble / all realisations instead of an agreement
#threshold. Forecast probability p = fraction of members (DHW >= 4: members 0-24, as 40) or of the 1000 realisations
#(bleaching >= 10%: hindcast member x impact-coefficient draw around the leave-one-year-out coefficients, zero baseline;
#identical to 41/44) that exceed the threshold. Scores, all / El Nino / non-El Nino (by target or survey month):
# - ROC area of p (threshold varied over all probability levels); reference: climatology (DHW: per-cell calendar-month
#   frequency, as 32/40; bleaching: continuous score slope x site x calendar-month climatological DHW, as Fig. 1d; its
#   p is ~0 almost everywhere, so a p-based reference would be degenerate)
# - Brier score and Brier skill score against climatology (DHW: calendar-month frequency, in-sample as 32; bleaching:
#   leave-one-year-out base rate of >= 10% bleaching in the stratum). DHW also "fair" Brier (ensemble-size corrected,
#   Ferro 2014: BS - p(1-p)/(M-1), M = 25), stored but not plotted
# - reliability: observed frequency vs mean p in probability bins
# - pooled member scores (suggested by M. Donat): contingency table pooled over members / realisations, i.e. expected
#   counts hits = sum p over events, false alarms = sum p over non-events: hit rate (mean p over events), false alarm
#   rate (mean p over non-events), false alarm ratio, frequency bias (sum p / events = expected / observed) and SEDI.
#   These are the scores of a single randomly drawn member, compared with the ensemble rule ">= 50% of members /
#   realisations" (as 40/41)
#Bleaching scores are also computed per region (Fig. 1e regions, all surveys; for the Brier skill score panels of
#40_yesno_skill.py regions loyo_yearboot / tuned).
#95% intervals: DHW by resampling target months (as 40), bleaching by resampling survey years (as 41/44); paired for
#differences. Writes only new files: data/skill/probabilistic_dhw.csv, model_outputs/probabilistic_bleaching.csv (strata
#and regions), *_reliability.csv, figs/hindcast_validation/probabilistic_skill.png (columns as the yes/no figures of 40: ROC area, Brier
#skill score, SEDI, hit rate, false alarm rate, false alarm ratio, frequency bias; pooled members solid, >= 50% rule
#dotted), figs/hindcast_validation/probabilistic_reliability.png. Run locally (after 37, as 41), before 40 loyo_yearboot / tuned.

rng=np.random.default_rng(1)
nboot=500
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
strata=["All","El Nino","non-El Nino"]
KEYS=["hit_rate","false_alarm_rate","false_alarm_ratio","freq_bias","sedi"]
rel_edges=np.array([0,0.02,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.98,1.0001])

def roc_area(P,N):
	"""ROC area from counts per ordered probability level (last axis); ties within a level count half (as 32/40)."""
	neg_below=np.cumsum(N,axis=-1)-N
	return (P*(neg_below+0.5*N)).sum(-1)/(P.sum(-1)*N.sum(-1))

def scores(P,N,p,M=None):
	"""Probabilistic and pooled scores from event (P) / non-event (N) counts at probability levels p (last axis;
	P, N may carry a leading bootstrap axis)."""
	tot=(P+N).sum(-1)
	out=dict(roc=roc_area(P,N),brier=(P*(1-p)**2+N*p**2).sum(-1)/tot,base_rate=P.sum(-1)/tot)
	if M is not None:
		out["brier_fair"]=out["brier"]-((P+N)*p*(1-p)).sum(-1)/(M-1)/tot
	pooled=yesno_metrics((P*p).sum(-1),(P*(1-p)).sum(-1),(N*p).sum(-1),(N*(1-p)).sum(-1))
	out.update({"pooled_" + k:v for k,v in pooled.items() if k in KEYS})
	yes=p>=0.5
	rule=yesno_metrics(P[...,yes].sum(-1),P[...,~yes].sum(-1),N[...,yes].sum(-1),N[...,~yes].sum(-1))
	out.update({"rule50_" + k:v for k,v in rule.items() if k in KEYS})
	return out

def reliability(P,N,p):
	k=np.digitize(p,rel_edges)-1
	n=np.bincount(k,weights=P+N,minlength=len(rel_edges)-1)
	return pd.DataFrame(dict(bin=np.arange(len(n)),n=n,mean_p=np.bincount(k,weights=(P+N)*p,minlength=len(n))/n,
		obs_freq=np.bincount(k,weights=P,minlength=len(n))/n)).query("n>0")

#### DHW >= 4 (counts per target month and probability level, 23 via local copies of the histograms) ####
H=hindcast_only(pd.concat([pd.read_parquet(f) for f in sorted(glob.glob("data/skill/roc_hist/roc_hist_*.parquet"))]))
H=H[H.threshold==4]
nlev={"fc":25,"clim":50}
rows,rel=[],[]
for l,d in H.groupby("lead_month"):
	targets=np.sort(d.target.unique())
	t=pd.DatetimeIndex(targets).to_period("M")
	el=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")) for a,b in windows],axis=0)
	for g,m in zip(strata,[np.ones(len(targets),bool),el,~el]):
		W=np.stack([np.bincount(rng.integers(0,m.sum(),m.sum()),minlength=m.sum()) for i in range(nboot)])
		pt,bt={},{}
		for src in ["fc","clim"]:
			ds=d[d.source==src]
			lev=np.arange(nlev[src]+1)
			P=ds.pivot_table(index="target",columns="bin",values="pos",aggfunc="sum",fill_value=0).reindex(index=targets,columns=lev,fill_value=0).values[m]
			N=ds.pivot_table(index="target",columns="bin",values="neg",aggfunc="sum",fill_value=0).reindex(index=targets,columns=lev,fill_value=0).values[m]
			p=lev/nlev[src]
			M=25 if src=="fc" else None
			pt[src]=scores(P.sum(0).astype(float),N.sum(0).astype(float),p,M)
			bt[src]=scores((W@P).astype(float),(W@N).astype(float),p,M)
			if src=="fc" and l in [1,4,7] and g!="non-El Nino":
				rel.append(reliability(P.sum(0),N.sum(0),p).assign(lead=l,stratum=g))
		bss=1-pt["fc"]["brier"]/pt["clim"]["brier"]
		pt["fc"]["bss"],bt["fc"]["bss"]=bss,1-bt["fc"]["brier"]/bt["clim"]["brier"]
		pt["fc"]["bss_fair"],bt["fc"]["bss_fair"]=1-pt["fc"]["brier_fair"]/pt["clim"]["brier"],1-bt["fc"]["brier_fair"]/bt["clim"]["brier"]
		pt["fc"]["roc_minus_clim"],bt["fc"]["roc_minus_clim"]=pt["fc"]["roc"]-pt["clim"]["roc"],bt["fc"]["roc"]-bt["clim"]["roc"]
		for src in ["fc","clim"]:
			for k,v in pt[src].items():
				rows.append(dict(source=src,lead=l,stratum=g,metric=k,value=float(v),lo=np.nanquantile(bt[src][k],0.025),
					hi=np.nanquantile(bt[src][k],0.975)))
Qd=pd.DataFrame(rows)
Qd.to_csv("data/skill/probabilistic_dhw.csv",index=False)
Rd=pd.concat(rel,ignore_index=True)
Rd.to_csv("data/skill/probabilistic_dhw_reliability.csv",index=False)
pd.set_option("display.width",250)
print("DHW >= 4")
print(Qd[(Qd.source=="fc")&Qd.lead.isin([1,4,7])&Qd.metric.isin(["roc","bss","bss_fair","pooled_hit_rate","pooled_false_alarm_rate",
	"pooled_freq_bias","pooled_sedi","rule50_sedi"])].pivot_table(index=["metric","stratum"],columns="lead",values="value").round(3).to_string())

#### Bleaching >= 10% (survey sample, member DHW and realisations identical to 41/44) ####
N_REAL=1000
thr=THR_ARG
D="data/bleach_validation/"
S=pd.read_csv(D + "surveys_" + VTAG + ".csv",low_memory=False).merge(pd.read_csv(D + "survey_clim_dhw" + ("_v2" if SPEC else "") + ".csv"),on="survey")
if SPEC:
	from impact import drop_excluded
	S=drop_excluded(S)  #targeted exclusions of 65 (v2 sample only)
	if T20:
		#Higher thresholds: only regions whose fitted response reaches the threshold within the observed heat range
		from impact import regions_reaching,Impact
		keep_m=regions_reaching(SPEC,THR_ARG)
		print("Threshold",THR_ARG,"% evaluated for models:",sorted(keep_m),flush=True)
		S=S[np.isin(Impact(SPEC).model_of(S.coord_id.values),list(keep_m))]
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
elnino=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")) for a,b in windows],axis=0)
smask={"All":np.ones(len(S),bool),"El Nino":elnino,"non-El Nino":~elnino}
S["region"]=S.coord_id.map(pd.read_csv("data/location_regions.csv").set_index("coord_id").region)
smask.update({r:(S.region==r).values for r in regions})
smask.update({r + "|El Nino":(S.region==r).values&elnino for r in regions})   #user 2026-10-30
if SPEC:
	#Combined Coral Triangle (one impact model for S and NE)
	pass
rng_b=np.random.default_rng(1)
L=pd.read_csv("model_outputs/global_linear_lat_coefs_loyo.csv").set_index("Date_Year")
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
eps=rng_b.multivariate_normal(np.zeros(2),vcov,size=N_REAL)
b0=S.Date_Year.map(L.b_DHW).values
b1=S.Date_Year.map(L.b_DHW_abs_lat).values
alat=S.Latitude_Degrees.abs().values
slope_real=(b0[:,None]+eps[None,:,0])+(b1[:,None]+eps[None,:,1])*alat[:,None]
pred_real=lambda dhw:slope_real*dhw
pred_central=lambda dhw:(b0+b1*alat)*dhw
if SPEC:
	from impact import Impact
	IM=Impact(SPEC)
	models=IM.model_of(S.coord_id.values)
	eps_m=IM.draws(N_REAL,rng_b)
	pred_real=lambda dhw:IM.bleach(np.broadcast_to(dhw,(len(S),N_REAL)),models,years=S.Date_Year.values,eps=eps_m)
	pred_central=lambda dhw:IM.bleach(dhw,models,years=S.Date_Year.values)
member_idx=np.arange(N_REAL)%nmem
#Baselines: zero (products 1 and 2) and, with a spec, the ecoregion fixed-effect baseline of 44 (product 3)
BASELINES={"Zero":np.zeros(len(S))}
#(the ecoregion fixed-effect baseline of 44 is no longer computed, user 2026-10-30: not needed per earlier tests)
if False:
	BASELINES["Ecoregion"]=S.survey.map(pd.read_csv(OUT + "survey_baselines.csv").set_index("survey").B_eco).values
def make_prob(Bv):
	prob,rocscore={},{}
	for l in [-1,0]+list(leads):
		dhw=DHW[l][:,member_idx] if l>0 else DHW[l]
		B=pred_real(np.broadcast_to(dhw,(len(S),N_REAL)) if dhw.shape[1]==1 else dhw)+Bv[:,None]
		prob[l]=(B>=thr).mean(1)
		#ROC score (user 2026-10-30): the same continuous score for forecasts and the climatological reference, the mean
		#predicted heat-driven bleaching over the realisations (threshold-free; the exceedance probability p is tied at 0
		#for most surveys at high thresholds and lost discrimination, e.g. 0.69 vs 0.77 for the Tropical Atlantic at 40%)
		rocscore[l]=B.mean(1)
	return prob,rocscore

#Leave-one-year-out climatological base rate per stratum (reference forecast for the Brier skill score)
years=S.Date_Year.values
uyears,year_idx=np.unique(years,return_inverse=True)
base={}
for k,m in smask.items():
	cnt=np.bincount(year_idx[m],minlength=len(uyears)).astype(float)
	ev=np.bincount(year_idx[m],weights=y[m],minlength=len(uyears))
	b=np.full(len(S),np.nan)
	b[m]=((ev.sum()-ev)/(cnt.sum()-cnt))[year_idx[m]]
	base[k]=b
Wy=np.stack([np.bincount(rng_b.integers(0,len(uyears),len(uyears)),minlength=len(uyears)) for i in range(nboot)]).astype(float)

def auc_w(score,yy,w):
	"""ROC area with survey weights (bootstrap multiplicities), ties count half (as 44)."""
	u,inv=np.unique(score,return_inverse=True)
	p=np.bincount(inv,weights=w*yy,minlength=len(u))
	n=np.bincount(inv,weights=w*(~yy),minlength=len(u))
	return (p*(np.cumsum(n)-n+0.5*n)).sum()/(p.sum()*n.sum())

def year_sums(v,m):
	return np.bincount(year_idx[m],weights=v[m],minlength=len(uyears))

rows,rel=[],[]
for bname,Bv in BASELINES.items():
	prob,rocscore=make_prob(Bv)
	if SPEC and bname=="Zero":
		#Per-survey forecast probabilities (zero baseline) for the shuffle significance test (56)
		pd.DataFrame({"survey":S.survey.values,"Date_Year":S.Date_Year.values,"Date_Month":S.Date_Month.values,"region":S.region.values,
			"y":y,"elnino":elnino,**{"p_" + str(l):prob[l] for l in [0]+list(leads)},**{"s_" + str(l):rocscore[l] for l in [0]+list(leads)},"clim_score":rocscore[-1]}).to_parquet(OUT + "survey_prob.parquet",index=False)
	for k,m in smask.items():
		yy=y[m]
		wsurv=lambda i:Wy[i][year_idx[m]]
		roc_clim_b=np.array([auc_w(rocscore[-1][m],yy,wsurv(i)) for i in range(nboot)])
		bs_ref=year_sums((y-base[k])**2,m)
		for l in [-1,0]+list(leads):
			p=prob[l]
			#Per-year sums: Brier, expected contingency counts (pooled members) and the 50% rule
			C=np.stack([year_sums((y-p)**2,m),year_sums(y*p,m),year_sums(y*(1-p),m),year_sums((1-y)*p,m),year_sums((1-y)*(1-p),m),
				year_sums(y*(p>=0.5),m),year_sums(y*(p<0.5),m),year_sums((1-y)*(p>=0.5),m),year_sums((1-y)*(p<0.5),m),
				year_sums(np.ones(len(S)),m),bs_ref],axis=1)
			def from_counts(c):
				tot=c[...,9]
				out=dict(brier=c[...,0]/tot,bss=1-c[...,0]/c[...,10],base_rate=(c[...,1]+c[...,2])/tot)
				out.update({"pooled_" + kk:v for kk,v in yesno_metrics(c[...,1],c[...,2],c[...,3],c[...,4]).items()
					if kk in KEYS})
				out.update({"rule50_" + kk:v for kk,v in yesno_metrics(c[...,5],c[...,6],c[...,7],c[...,8]).items()
					if kk in KEYS})
				return out
			pt,bt=from_counts(C.sum(0)),from_counts(Wy@C)
			pt["roc"]=auc_w(rocscore[l][m],yy,np.ones(m.sum()))
			bt["roc"]=np.array([auc_w(rocscore[l][m],yy,wsurv(i)) for i in range(nboot)])
			pt["roc_minus_clim"],bt["roc_minus_clim"]=pt["roc"]-auc_w(rocscore[-1][m],yy,np.ones(m.sum())),bt["roc"]-roc_clim_b
			for kk,v in pt.items():
				rows.append(dict(**({"baseline":bname} if SPEC else {}),lead=l,stratum=k,metric=kk,value=float(v),lo=np.nanquantile(bt[kk],0.025),hi=np.nanquantile(bt[kk],0.975)))
			if l in [0,1,4,7] and k in ["All","El Nino"]:
				rel.append(reliability(yy.astype(float),(~yy).astype(float),p[m]).assign(lead=l,stratum=k,**({"baseline":bname} if SPEC else {})))
Qb=pd.DataFrame(rows)
Qb.to_csv(OUT + "probabilistic_bleaching.csv",index=False)
Rb=pd.concat(rel,ignore_index=True)
Rb.to_csv(OUT + "probabilistic_bleaching_reliability.csv",index=False)
if SPEC:
	#Figures of this script: zero baseline (the ecoregion baseline is plotted by 54)
	Qb=Qb[Qb.baseline=="Zero"]
	Rb=Rb[Rb.baseline=="Zero"]
print("Bleaching >= 10%")
print(Qb[Qb.lead.isin([-1,0,1,4,7])&Qb.stratum.isin(strata)&Qb.metric.isin(["roc","bss","pooled_hit_rate","pooled_false_alarm_rate","pooled_freq_bias",
	"pooled_sedi","rule50_sedi"])].pivot_table(index=["metric","stratum"],columns="lead",values="value").round(3).to_string())

#### Figures ####
scol={"All":"k","El Nino":"#eb6834","non-El Nino":"#1baf7a"}
slab={"All":"All","El Nino":"El Niño","non-El Nino":"Non-El Niño"}
lcol={0:"0.45",1:"#2a78d6",4:"#eda100",7:"#e87ba4"}

def lead_panel(ax,Q,metric,obs,ref=None,clim_metric=None,dashed_metric=None):
	for j,k in enumerate(strata):
		d=Q[(Q.stratum==k)&(Q.metric==metric)].set_index("lead")
		dx=(j-1)*0.12
		ax.fill_between(leads,d.loc[leads,"lo"],d.loc[leads,"hi"],color=scol[k],alpha=0.1,lw=0)
		sig=np.ones(len(leads),bool)
		if metric=="roc":
			dd=Q[(Q.stratum==k)&(Q.metric=="roc_minus_clim")].set_index("lead").loc[leads]
			sig=((dd.lo>0)|(dd.hi<0)).values
		elif metric=="bss":
			sig=(d.loc[leads,"lo"]>0).values
		ax.plot(leads,d.loc[leads,"value"],color=scol[k],lw=1.3,label=slab[k])
		ax.scatter(leads,d.loc[leads,"value"],s=9,color=np.where(sig,scol[k],"white"),edgecolor=scol[k],lw=0.8,zorder=3)
		if obs:
			o=d.loc[0]
			ax.errorbar([xo+dx],[o.value],yerr=[[o.value-o.lo],[o.hi-o.value]],fmt="o",color=scol[k],ms=3,elinewidth=0.9)
		if clim_metric is not None:
			c=Q[(Q.stratum==k)&(Q.metric==clim_metric[0])]
			c=c[c.lead==clim_metric[1]] if clim_metric[1] is not None else c
			ax.axhline(c.value.mean(),color=scol[k],lw=0.8,ls="--",zorder=0)
		if dashed_metric is not None:
			e=Q[(Q.stratum==k)&(Q.metric==dashed_metric)].set_index("lead")
			ax.plot(leads,e.loc[leads,"value"],color=scol[k],lw=0.7,ls=":")
			if obs:
				ax.plot([xo+dx],[e.loc[0,"value"]],"x",color=scol[k],ms=3,mew=0.7)
	if ref is not None:
		ax.axhline(ref,color="0.6",lw=0.6,ls=":")
	ax.set_xticks(([xo] if obs else [])+list(leads))
	ax.set_xticklabels((["Obs."] if obs else [])+[str(l) for l in leads])
	if obs:
		ax.axvline(0.2,color="0.85",lw=0.6)
	ax.set_xlabel("Forecast lead month")

def rel_panel(ax,R,k,leads_show):
	ax.plot([0,1],[0,1],color="0.6",lw=0.6,ls=":")
	for l in leads_show:
		d=R[(R.stratum==k)&(R.lead==l)]
		ax.plot(d.mean_p,d.obs_freq,color=lcol[l],lw=1,label="Obs. DHW" if l==0 else "Lead " + str(l))
		ax.scatter(d.mean_p,d.obs_freq,s=3+25*np.sqrt(d.n/d.n.sum()),color=lcol[l],zorder=3,lw=0)
	ax.set_xlim(0,1)
	ax.set_ylim(0,1)
	ax.set_xlabel("Forecast probability")
	ax.set_ylabel("Observed frequency")
	ax.set_title("All" if k=="All" else "El Niño",fontsize=7)

Qdf=Qd[Qd.source=="fc"].copy()
Qdf=pd.concat([Qdf,Qd[(Qd.source=="clim")&(Qd.metric=="roc")].assign(metric="roc_clim")])
Qbf=pd.concat([Qb,Qb[(Qb.lead==-1)&(Qb.metric=="roc")].assign(metric="roc_clim")])

#Figure: columns as the yes/no figures (40); probabilistic scores of p (ROC area, Brier skill score) and pooled-member
#contingency scores (solid) with the >= 50% rule (dotted)
mets=[("roc","ROC area",0.5,None),("bss","Brier skill score",0,None),("pooled_sedi","SEDI",0,"rule50_sedi"),
	("pooled_hit_rate","Hit rate",None,"rule50_hit_rate"),("pooled_false_alarm_rate","False alarm rate",None,"rule50_false_alarm_rate"),
	("pooled_false_alarm_ratio","False alarm ratio",None,"rule50_false_alarm_ratio"),("pooled_freq_bias","Frequency bias",1,"rule50_freq_bias")]
fig,axs=plt.subplots(2,7,figsize=(WIDTH*7/5,4.4))
for j,(m,lab,ref,m50) in enumerate(mets):
	lead_panel(axs[0,j],Qdf,m,False,ref,("roc_clim",None) if m=="roc" else None,m50)
	lead_panel(axs[1,j],Qbf,m,True,ref,("roc_clim",None) if m=="roc" else None,m50)
	for r in range(2):
		axs[r,j].set_ylabel(lab)
		if j>=3:
			axs[r,j].set_ylim(0,1.6 if m=="pooled_freq_bias" else 1)
for r in range(2):
	axs[r,2].set_ylim(-0.1,1)
axs[0,0].set_ylim(0.85,1.0)
axs[1,0].set_ylim(0.45,0.85)
axs[0,0].text(-0.68,0.5,"DHW ≥ 4",transform=axs[0,0].transAxes,rotation=90,va="center",ha="center",fontsize=7,fontweight="bold")
axs[1,0].text(-0.68,0.5,"Bleaching ≥ 10%",transform=axs[1,0].transAxes,rotation=90,va="center",ha="center",fontsize=7,fontweight="bold")
for i,ax in enumerate(axs.ravel()):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.tick_params(labelsize=6)
	ax.xaxis.label.set_size(6.5)
	ax.yaxis.label.set_size(7)
	ax.text(-0.02,1.04,"abcdefghijklmn"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h,l=axs[0,0].get_legend_handles_labels()
h+=[plt.Line2D([],[],color="0.4",lw=0.8,ls="--"),plt.Line2D([],[],color="0.4",lw=1.3),plt.Line2D([],[],color="0.4",lw=0.7,ls=":")]
l+=["Climatology","All members / realisations","≥ 50% agree"]
fig.legend(h,l,loc="upper center",ncol=6,frameon=False,fontsize=7)
fig.tight_layout(rect=(0.035,0,1,0.94),w_pad=0.6)
fig.savefig(FIG + "probabilistic_skill.png",dpi=300)
print("Saved figs/hindcast_validation/probabilistic_skill.png")

#Reliability (all, El Nino)
fig,axs=plt.subplots(2,2,figsize=(WIDTH*0.55,4.6))
for j,k in enumerate(["All","El Nino"]):
	rel_panel(axs[0,j],Rd,k,[1,4,7])
	rel_panel(axs[1,j],Rb,k,[0,1,4,7])
for r in range(2):
	axs[r,0].legend(frameon=False,fontsize=5.5,loc="upper left",handlelength=1.2)
axs[0,0].text(-0.45,0.5,"DHW ≥ 4",transform=axs[0,0].transAxes,rotation=90,va="center",ha="center",fontsize=7,fontweight="bold")
axs[1,0].text(-0.45,0.5,"Bleaching ≥ 10%",transform=axs[1,0].transAxes,rotation=90,va="center",ha="center",fontsize=7,fontweight="bold")
for i,ax in enumerate(axs.ravel()):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.tick_params(labelsize=6)
	ax.xaxis.label.set_size(6.5)
	ax.yaxis.label.set_size(7)
	ax.text(-0.02,1.04,"abcd"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.tight_layout(rect=(0.04,0,1,1))
fig.savefig(FIG + "probabilistic_reliability.png",dpi=300)
print("Saved figs/hindcast_validation/probabilistic_reliability.png")
