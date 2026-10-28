import glob
import sys
import numpy as np
import pandas as pd
from coracle_utils import hindcast_only
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skillplots import leads,roc_panel,yesno_metrics,regions,rlab,rcol
apply_figstyle()

#Threshold-free (ROC area) and yes/no scores side by side, globally, for all / El Nino / non-El Nino target months
#(default) or per region (argument "regions"; Fig. 1e regions plus all locations/surveys):
# DHW >= 4 (as Fig. 1c): yes = >= 50% of members 0-24 (13 of 25) reach DHW >= 4 (the exposure definition);
#    climatology yes = calendar-month frequency >= 0.5; cell level, counts from 23's probability histograms
#    (copied to data/skill/roc_hist/); 95% intervals by resampling target months (as 32)
# bleaching >= 10% (as Fig. 1d, e): yes = predicted heat-driven bleaching (global impact model, ensemble mean) >= 10%;
#    from 31 (intervals by resampling sites, or survey years)
#Scores: ROC area, Brier skill score, SEDI (Symmetric Extremal Dependence Index, base-rate independent; Ferro and
#Stephenson 2011, as used for marine heatwave forecasts by Jacox et al. 2022), hit rate, false alarm rate, false alarm
#ratio, frequency bias. Brier skill score of the forecast probability p (fraction of members / realisations above the
#threshold; threshold-free like ROC area): DHW vs the calendar-month climatological frequency (from the histograms);
#bleaching vs the leave-one-year-out base rate, from 47_probabilistic_skill.py (1000 realisations, LOYO coefficients,
#year-resampled), so only shown for loyo_yearboot and tuned (blank panel otherwise). Filled markers: BSS > 0.
#Significance (hollow markers = not significant), paired bootstrap (forecast and reference on the same resamples):
#ROC area, forecast minus climatology (DHW and bleaching); SEDI, forecast minus climatology for DHW, SEDI > 0 for
#bleaching (the climatological bleaching prediction never reaches 10%, so its SEDI is undefined). Bleaching false alarm
#ratio and SEDI blanked where fewer than 10 surveys are forecast to bleach (affects small regions).
#Other arguments (output suffix): "loyo", bleaching from the leave-one-year-out impact-model fits (31 loyo);
#"yearboot" / "loyo_yearboot", bleaching intervals from resampling survey years instead of sites (31 *_yearboot);
#"tuned" (exploratory), bleaching yes/no scores of the member-agreement rule tuned to frequency bias 1 (41; LOYO, year-
#resampled), with ROC area as loyo_yearboot.
#Usage: python 40_yesno_skill.py [regions] [loyo|yearboot|loyo_yearboot|tuned]
#Run locally.

args=sys.argv[1:]
by_region="regions" in args
args=[a for a in args if a!="regions"]
suffix="_" + args[0] if args else ""
D="data/skill/"
rng=np.random.default_rng(1)
nboot=500

def roc_area(P,N):
	"""ROC area from counts per ordered probability bin (last axis); ties within a bin count half (as 32)."""
	neg_below=np.cumsum(N,axis=-1)-N
	return (P*(neg_below+0.5*N)).sum(-1)/(P.sum(-1)*N.sum(-1))

#### DHW: counts per target month and probability bin ####
H=hindcast_only(pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D + "roc_hist/roc_hist_*.parquet"))]))
H=H[H.threshold==4]
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
#Yes: >= 13 of 25 members (bins count members); climatology bins are 1/50 steps of frequency
yes_bin={"fc":13,"clim":25}
if by_region:
	groups=[("All",None,None)] + [(r,r,None) for r in regions]
else:
	groups=[("All",None,None),("El Nino",None,True),("non-El Nino",None,False)]
rows=[]
for l,d in H.groupby("lead_month"):
	targets=np.sort(d.target.unique())
	t=pd.DatetimeIndex(targets).to_period("M")
	el=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")) for a,b in windows],axis=0)
	for g,reg,elsel in groups:
		dg=d if reg is None else d[d.region==reg]
		m=np.ones(len(targets),bool) if elsel is None else (el if elsel else ~el)
		W=np.stack([np.bincount(rng.integers(0,m.sum(),m.sum()),minlength=m.sum()) for i in range(nboot)])
		pt,bt={},{}
		brier={}
		for src in ["fc","clim"]:
			ds=dg[dg.source==src]
			P=ds.pivot_table(index="target",columns="bin",values="pos",aggfunc="sum",fill_value=0).reindex(targets,fill_value=0).sort_index(axis=1).values[m]
			N=ds.pivot_table(index="target",columns="bin",values="neg",aggfunc="sum",fill_value=0).reindex(targets,fill_value=0).sort_index(axis=1).values[m]
			bins=np.sort(ds.bin.unique())
			yes=bins>=yes_bin[src]
			Pb,Nb=W@P,W@N
			#Brier score of p (bins count members of 25, or climatological frequency in 1/50 steps)
			p=bins/(25 if src=="fc" else 50)
			brier[src]=[(X*(1-p)**2+Y*p**2).sum(-1)/(X+Y).sum(-1) for X,Y in [(P.sum(0),N.sum(0)),(Pb,Nb)]]
			pt[src]=dict(roc=roc_area(P.sum(0),N.sum(0)),**yesno_metrics(P.sum(0)[yes].sum(),P.sum(0)[~yes].sum(),N.sum(0)[yes].sum(),N.sum(0)[~yes].sum()))
			bt[src]=dict(roc=roc_area(Pb,Nb),**yesno_metrics(Pb[:,yes].sum(1),Pb[:,~yes].sum(1),Nb[:,yes].sum(1),Nb[:,~yes].sum(1)))
			for name,v in pt[src].items():
				rows.append(dict(source=src,lead=l,group=g,metric=name,value=float(v),lo=np.nanquantile(bt[src][name],0.025),
					hi=np.nanquantile(bt[src][name],0.975)))
		#Brier skill score vs climatology (paired)
		bss_b=1-brier["fc"][1]/brier["clim"][1]
		rows.append(dict(source="fc",lead=l,group=g,metric="bss",value=float(1-brier["fc"][0]/brier["clim"][0]),
			lo=np.nanquantile(bss_b,0.025),hi=np.nanquantile(bss_b,0.975)))
		#Forecast minus climatology (paired)
		for name in ["roc","sedi"]:
			dd=bt["fc"][name]-bt["clim"][name]
			rows.append(dict(source="fc",lead=l,group=g,metric=name + "_minus_clim",value=float(pt["fc"][name]-pt["clim"][name]),
				lo=np.nanquantile(dd,0.025),hi=np.nanquantile(dd,0.975)))
Yd=pd.DataFrame(rows)
Yd.to_csv(D + "dhw_yesno" + ("_regions" if by_region else "") + ".csv",index=False)
pd.set_option("display.width",250)
print(Yd[(Yd.lead.isin([1,4,7]))&Yd.metric.isin(["roc","roc_minus_clim","sedi","sedi_minus_clim"])&(Yd.source=="fc")].pivot_table(
	index=["metric","group"],columns="lead",values="value").round(3).to_string())

#### Bleaching (31; "tuned": yes/no scores of the tuned member-agreement rule from 41, ROC as loyo_yearboot) ####
tuned=suffix=="_tuned"
src=suffix if not tuned else "_loyo_yearboot"
if by_region:
	Qb=pd.read_csv("model_outputs/bleaching_scores_by_region" + src + ".csv")
	if tuned:
		A=pd.read_csv("model_outputs/bleaching_agreement_scores_by_region.csv")
		#Climatology (lead -1) is not defined for the agreement rule
		A=pd.concat([A,A[A.lead==0].assign(lead=-1,value=np.nan,lo=np.nan,hi=np.nan)],ignore_index=True)
		Qb=pd.concat([Qb[Qb.metric=="roc"],A],ignore_index=True)
else:
	Rb=pd.read_csv("model_outputs/bleaching_roc_pooled" + src + ".csv").rename(columns={"stratum":"group","auc":"value","auc_lo":"lo","auc_hi":"hi"})
	if tuned:
		Yb=pd.read_csv("model_outputs/bleaching_agreement_scores.csv")
		Yb=Yb[Yb.rule=="Tuned k"].drop(columns="rule").rename(columns={"stratum":"group"})
		#Climatology (lead -1) is not defined for the agreement rule
		Yb=pd.concat([Yb,Yb[Yb.lead==0].assign(lead=-1,value=np.nan,lo=np.nan,hi=np.nan)],ignore_index=True)
	else:
		Yb=pd.read_csv("model_outputs/bleaching_yesno" + suffix + ".csv").rename(columns={"stratum":"group"})
	Qb=pd.concat([Rb.assign(metric="roc"),Yb],ignore_index=True)
#Brier skill score of the realisation probability (47), leave-one-year-out and year-resampled
if suffix in ["_loyo_yearboot","_tuned"]:
	B=pd.read_csv("model_outputs/probabilistic_bleaching.csv").rename(columns={"stratum":"group"})
	B=B[(B.metric=="bss")&(B.lead>=0)]
	B=pd.concat([B,B[B.lead==0].assign(lead=-1,value=np.nan,lo=np.nan,hi=np.nan)],ignore_index=True)
	Qb=pd.concat([Qb,B],ignore_index=True)

#### Figure: rows DHW / bleaching, columns ROC area, Brier skill score, SEDI, hit rate, false alarm rate, false alarm ratio,
#### frequency bias ####
if by_region:
	gnames=["All"] + regions
	gcol=dict(rcol,All="k")
	glab=dict(rlab,All="All")
else:
	gnames=["All","El Nino","non-El Nino"]
	gcol={"All":"k","El Nino":"#eb6834","non-El Nino":"#1baf7a"}
	glab={"All":"All","El Nino":"El Niño","non-El Nino":"Non-El Niño"}
metrics=[("roc","ROC area",0.5),("bss","Brier skill score",0),("sedi","SEDI",0),("hit_rate","Hit rate",None),("false_alarm_rate","False alarm rate",None),("false_alarm_ratio","False alarm ratio",None),
	("freq_bias","Frequency bias",1)]

def as_auc(d):
	"""Rename a score's columns to those roc_panel reads."""
	return d.rename(columns={"value":"auc","lo":"auc_lo","hi":"auc_hi"})

def dhw_series(metric):
	series=[]
	for g in gnames:
		f=as_auc(Yd[(Yd.source=="fc")&(Yd.group==g)&(Yd.metric==metric)].sort_values("lead")).reset_index(drop=True)
		if metric in ["roc","sedi"]:
			dd=Yd[(Yd.source=="fc")&(Yd.group==g)&(Yd.metric==metric + "_minus_clim")].sort_values("lead")
			f["sig"]=((dd.lo>0)|(dd.hi<0)).values
		elif metric=="bss":
			f["sig"]=(f.auc_lo>0).values
		#Climatology varies little by lead (each lead pools the same target months); use the lead mean. Per region,
		#climatology is shown for ROC area and SEDI only
		show=(not by_region or metric in ["roc","sedi"]) and metric!="bss"
		clim=Yd[(Yd.source=="clim")&(Yd.group==g)&(Yd.metric==metric)].value.mean() if show else np.nan
		series.append((glab[g],gcol[g],clim,None,f))
	return series

MIN_YES=10

def bleaching_series(metric):
	series=[]
	for g in gnames:
		d=as_auc(Qb[(Qb.group==g)&(Qb.metric==metric)]).set_index("lead")
		if len(d)==0:
			continue
		#False alarm ratio and SEDI are meaningless with only a handful of "yes" forecasts (e.g. 0/1, 1/1): blank where
		#fewer than MIN_YES surveys are forecast to bleach (yes count = frequency bias x bleached surveys)
		if metric in ["false_alarm_ratio","sedi"]:
			fb=Qb[(Qb.group==g)&(Qb.metric=="freq_bias")].set_index("lead").value
			nb=Qb[(Qb.group==g)&(Qb.metric=="freq_bias")].set_index("lead").n_bleached if "n_bleached" in Qb.columns else None
			nyes=fb*(nb if nb is not None else np.inf)
			d.loc[nyes.reindex(d.index)<MIN_YES,["auc","auc_lo","auc_hi"]]=np.nan
		if metric=="roc":
			d["sig"]=(d.diff_lo>0)|(d.diff_hi<0)
		elif metric in ["sedi","bss"]:
			d["sig"]=d.auc_lo>0
		series.append((glab[g],gcol[g],d.loc[-1,"auc"],tuple(d.loc[0,["auc","auc_lo","auc_hi"]]),d.loc[1:7]))
	return series

fig,axs=plt.subplots(2,7,figsize=(WIDTH*7/5,4.4 if by_region else 4.2))
for j,(metric,label,ref) in enumerate(metrics):
	roc_panel(axs[0,j],dhw_series(metric),label,with_obs=False,ref=ref)
	roc_panel(axs[1,j],bleaching_series(metric),label,ref=ref)
for i,ax in enumerate(axs.ravel()):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.tick_params(labelsize=6)
	ax.xaxis.label.set_size(6)
	ax.yaxis.label.set_size(7)
	ax.text(-0.02,1.04,"abcdefghijklmn"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
if by_region:
	axs[0,0].set_ylim(0.75,1.0)
	axs[1,0].set_ylim(0.3,1.0)
else:
	axs[0,0].set_ylim(0.85,1.0)
	axs[1,0].set_ylim((0.45,0.85) if ("yearboot" in suffix or tuned) else (0.5,0.8))
for ax in axs[:,2]:
	ax.set_ylim(-0.3 if by_region else -0.1,1.0)
for ax in list(axs[:,3])+list(axs[:,4])+list(axs[:,5]):
	ax.set_ylim(0,1)
axs[0,6].set_ylim(0,1.6)
axs[1,6].set_ylim(0,2.2 if tuned else 1.6)
axs[0,0].text(-0.68,0.5,"DHW ≥ 4",transform=axs[0,0].transAxes,rotation=90,va="center",ha="center",fontsize=7,fontweight="bold")
axs[1,0].text(-0.68,0.5,"Bleaching ≥ 10%",transform=axs[1,0].transAxes,rotation=90,va="center",ha="center",fontsize=7,fontweight="bold")
h,l=axs[0,0].get_legend_handles_labels()
h.append(plt.Line2D([],[],color="0.4",lw=0.8,ls="--"))
l.append("Climatology")
fig.legend(h,l,loc="upper center",ncol=len(l),frameon=False,fontsize=6 if by_region else 7,columnspacing=1.0,handlelength=1.5)
fig.tight_layout(rect=(0.035,0,1,0.95),w_pad=0.6)
out="figs/hindcast_validation/yesno_skill" + ("_regions" if by_region else "") + suffix + ".png"
fig.savefig(out,dpi=300)
print("Saved " + out)
