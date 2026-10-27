import glob
import sys
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skillplots import leads,roc_panel,yesno_metrics
apply_figstyle()

#Threshold-free (ROC area) and yes/no scores side by side, globally, all / El Nino / non-El Nino:
# DHW >= 4 (as Fig. 1c): yes = >= 50% of members 0-24 (13 of 25) reach DHW >= 4 (the exposure definition);
#    climatology yes = calendar-month frequency >= 0.5; cell level, counts from 23's probability histograms
#    (copied to data/skill/roc_hist/); 95% intervals by resampling target months (as 32)
# bleaching >= 10% (as Fig. 1d): yes = predicted heat-driven bleaching (global impact model, ensemble mean) >= 10%;
#    from 31 (bleaching_yesno.csv; intervals by resampling sites)
#Scores: ROC area, SEDI (Symmetric Extremal Dependence Index, base-rate independent; Ferro and Stephenson 2011,
#as used for marine heatwave forecasts by Jacox et al. 2022), hit rate, false alarm ratio, frequency bias.
#Significance (hollow markers = not significant): DHW, paired bootstrap of SEDI(forecast) - SEDI(climatology);
#bleaching, SEDI > 0 (the climatological bleaching prediction never reaches 10%, so its SEDI is undefined).
#Optional argument (output suffix): "loyo", bleaching row from the leave-one-year-out impact-model fits (31 loyo);
#"yearboot" / "loyo_yearboot", bleaching intervals from resampling survey years instead of sites (31 *_yearboot).
#Run locally.

D="data/skill/"
rng=np.random.default_rng(1)
nboot=500

#### DHW contingency counts per target month ####
H=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D + "roc_hist/roc_hist_*.parquet"))])
H=H[H.threshold==4]
#Yes: >= 13 of 25 members (bins count members); climatology bins are 1/50 steps of frequency
H["yes"]=np.where(H.source=="fc",H.bin>=13,H.bin>=25)
C=H.groupby(["source","lead_month","target","yes"])[["pos","neg"]].sum().unstack("yes",fill_value=0)
C.columns=[("h" if p=="pos" else "fa") if y else ("m" if p=="pos" else "cn") for p,y in C.columns]
C=C.reset_index()
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
t=pd.DatetimeIndex(C.target).to_period("M")
C["elnino"]=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")) for a,b in windows],axis=0)
rows=[]
for l,d in C.groupby("lead_month"):
	#Forecast and climatology on the same target months, resampled with the same weights (paired bootstrap)
	X={src:g.set_index("target").sort_index()[["h","m","fa","cn"]].astype(float) for src,g in d.groupby("source")}
	X["clim"]=X["clim"].reindex(X["fc"].index,fill_value=0)
	el=d.drop_duplicates("target").set_index("target").elnino.reindex(X["fc"].index).values
	for k,m in [("All",np.ones(len(el),bool)),("El Nino",el),("non-El Nino",~el)]:
		W=np.stack([np.bincount(rng.integers(0,m.sum(),m.sum()),minlength=m.sum()) for i in range(nboot)])
		boot,pt={},{}
		for src in ["fc","clim"]:
			Xm=X[src].values[m]
			point=yesno_metrics(*Xm.sum(0))
			pt[src]=point
			Xb=W@Xm
			boot[src]=yesno_metrics(Xb[:,0],Xb[:,1],Xb[:,2],Xb[:,3])
			for name,v in point.items():
				rows.append(dict(source=src,lead=l,stratum=k,metric=name,value=float(v),lo=np.nanquantile(boot[src][name],0.025),
					hi=np.nanquantile(boot[src][name],0.975)))
		#Forecast minus climatology SEDI (paired)
		dd=boot["fc"]["sedi"]-boot["clim"]["sedi"]
		rows.append(dict(source="fc",lead=l,stratum=k,metric="sedi_minus_clim",value=float(pt["fc"]["sedi"]-pt["clim"]["sedi"]),
			lo=np.nanquantile(dd,0.025),hi=np.nanquantile(dd,0.975)))
Yd=pd.DataFrame(rows)
Yd.to_csv(D + "dhw_yesno.csv",index=False)
pd.set_option("display.width",250)
print(Yd[(Yd.lead.isin([1,4,7]))&Yd.metric.isin(["hit_rate","false_alarm_ratio","freq_bias","sedi"])].pivot_table(
	index=["metric","source","stratum"],columns="lead",values="value").round(3).to_string())

#### Figure: rows DHW / bleaching, columns ROC area, SEDI, hit rate, false alarm ratio, frequency bias ####
Rd=pd.read_csv(D + "dhw_roc.csv")
Rd=Rd[Rd.threshold==4]
suffix="_" + sys.argv[1] if len(sys.argv)>1 else ""
Rb=pd.read_csv("model_outputs/bleaching_roc_pooled" + suffix + ".csv")
Yb=pd.read_csv("model_outputs/bleaching_yesno" + suffix + ".csv")
strata=["All","El Nino","non-El Nino"]
scol={"All":"k","El Nino":"#eb6834","non-El Nino":"#1baf7a"}
slab={"All":"All","El Nino":"El Niño","non-El Nino":"Non-El Niño"}
metrics=[("roc","ROC area",0.5),("sedi","SEDI",0),("hit_rate","Hit rate",None),("false_alarm_ratio","False alarm ratio",None),
	("freq_bias","Frequency bias",1)]

def as_auc(d,col="value"):
	"""Rename a score's columns to those roc_panel reads."""
	return d.rename(columns={col:"auc","lo":"auc_lo","hi":"auc_hi"})

def dhw_series(metric):
	series=[]
	for k in strata:
		if metric=="roc":
			f=Rd[(Rd.source=="fc")&(Rd.stratum==k)].sort_values("lead_month")
			clim=Rd[(Rd.source=="clim")&(Rd.stratum==k)&(Rd.lead_month==1)].auc.iloc[0]
		else:
			f=as_auc(Yd[(Yd.source=="fc")&(Yd.stratum==k)&(Yd.metric==metric)].sort_values("lead"))
			if metric=="sedi":
				dd=Yd[(Yd.source=="fc")&(Yd.stratum==k)&(Yd.metric=="sedi_minus_clim")].sort_values("lead")
				f["sig"]=((dd.lo>0)|(dd.hi<0)).values
			c=Yd[(Yd.source=="clim")&(Yd.stratum==k)&(Yd.metric==metric)]
			#Climatology varies little by lead (each lead pools the same target months); use the lead mean
			clim=c.value.mean()
		series.append((slab[k],scol[k],clim,None,f))
	return series

def bleaching_series(metric):
	series=[]
	for k in strata:
		if metric=="roc":
			d=Rb[Rb.stratum==k].set_index("lead")
		else:
			d=as_auc(Yb[(Yb.stratum==k)&(Yb.metric==metric)]).set_index("lead")
			if metric=="sedi":
				d["sig"]=d.auc_lo>0
		series.append((slab[k],scol[k],d.loc[-1,"auc"],tuple(d.loc[0,["auc","auc_lo","auc_hi"]]),d.loc[1:7]))
	return series

fig,axs=plt.subplots(2,5,figsize=(WIDTH,4.2))
for j,(metric,label,ref) in enumerate(metrics):
	roc_panel(axs[0,j],dhw_series(metric),label,with_obs=False,ref=ref)
	roc_panel(axs[1,j],bleaching_series(metric),label,ref=ref)
for i,ax in enumerate(axs.ravel()):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.tick_params(labelsize=6)
	ax.xaxis.label.set_size(6)
	ax.yaxis.label.set_size(7)
	ax.text(-0.02,1.04,"abcdefghij"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
axs[0,0].set_ylim(0.85,1.0)
axs[1,0].set_ylim((0.45,0.85) if "yearboot" in suffix else (0.5,0.8))
for ax in axs[:,1]:
	ax.set_ylim(-0.1,1.0)
for ax in list(axs[:,2])+list(axs[:,3]):
	ax.set_ylim(0,1)
axs[0,4].set_ylim(0,1.6)
axs[1,4].set_ylim(0,1.6)
axs[0,0].text(-0.62,0.5,"DHW ≥ 4",transform=axs[0,0].transAxes,rotation=90,va="center",ha="center",fontsize=7,fontweight="bold")
axs[1,0].text(-0.62,0.5,"Bleaching ≥ 10%",transform=axs[1,0].transAxes,rotation=90,va="center",ha="center",fontsize=7,fontweight="bold")
h,l=axs[0,0].get_legend_handles_labels()
h.append(plt.Line2D([],[],color="0.4",lw=0.8,ls="--"))
l.append("Climatology")
fig.legend(h,l,loc="upper center",ncol=4,frameon=False,fontsize=7)
fig.tight_layout(rect=(0.035,0,1,0.95),w_pad=0.6)
fig.savefig("figs/yesno_skill" + suffix + ".png",dpi=300)
print("Saved figs/yesno_skill" + suffix + ".png")
