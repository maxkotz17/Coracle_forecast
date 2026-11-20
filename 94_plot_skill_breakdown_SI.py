import sys
import os
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from skillplots import leads,regions,rlab,rcol,bleach_regions
apply_figstyle()

#SI skill breakdown (user 2026-11-05; since 2026-11-20 on the leave-out test: leave-5-years-out (L5YO) bias-adjusted DHW, with
#leave-one-year-out k, climatology and impact models; DHW >= 4 and bleaching >= 30% only; the former main figure
#skill_overview_main.png is replaced by 108's Figure 1). Columns: aggregate SEDI (tuned k: DHW 76 l5yo sedi_k; bleaching k tuned at
#30%, 75 t30 l5yo P2; all / El Nino / non-El Nino) | temporal skill (within-cell SEDI over years, 76 l5yo / within-site SEDI over
#seasons, 75 t30 l5yo; pooled and per province) | spatial skill (SEDI within target months / seasons over all provinces, black, and
#within province-months / -seasons, purple; climatology dashed). Temporal and spatial scores are frequency-matched: in every group the
#observed number of events is called from the top of the score (DHW: member fraction >= 4; bleaching: mean predicted bleaching), so
#no k is used. Filled = significant (one-sided 95th percentile: vs the flat leave-one-year-out climatology for the aggregate and
#spatial panels, vs zero for the temporal ones; per-province bleaching timing without a test, as 60).
#Usage: python 94_plot_skill_figures.py [spec, default v2_mixed] -> figs/hindcast_validation/<spec>/l5yo/skill_breakdown_SI.png

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
OUT="model_outputs/" + SPEC + "/l5yo/"
D="data/skill/l5yo/"
FIG="figs/hindcast_validation/" + SPEC + "/l5yo/"
os.makedirs(FIG,exist_ok=True)
scol={"All":"k","El Nino":"#eb6834","non-El Nino":"#1baf7a"}
slab={"All":"All","El Nino":"El Niño","non-El Nino":"Non-El Niño"}
SCALE2="#8e5cc2"
X=np.arange(0,8)
XO=-0.6

def line(ax,x,v,sig,c,lab,lw=1.2,zorder=2):
	ax.plot(x,v,color=c,lw=lw,label=lab,zorder=zorder)
	ax.scatter(x,v,s=8,color=c,facecolors=np.where(sig,c,"white"),linewidths=0.7,zorder=zorder+1)
def panel(ax,T,key,groups,metric=None,obs=True,clim=True,test=True,lw=1.2,col=None,lab=None):
	"""Value by lead per group (as 60), filled = significant (SEDI also > 0); climatology dashed (lead-1 value)."""
	for g in groups:
		d=T[(T[key]==g)&((T.metric==metric) if metric else True)].set_index("lead").reindex(X if obs else leads)
		c=(col or {}).get(g,scol.get(g,rcol.get(g,"k")))
		sig=d.significant.astype("boolean").fillna(False).values.astype(bool) if test else np.ones(len(d),bool)
		if metric is None or metric.startswith("sedi"):
			sig&=(d.value>0).values
		line(ax,np.where(d.index==0,XO,d.index),d.value.values,sig,c,(lab or {}).get(g,slab.get(g,rlab.get(g,g))),lw=lw,zorder=3 if lw>1.2 else 2)
		if clim:
			ax.axhline(d.clim.get(1,np.nan),color=c,ls="--",lw=0.7,zorder=0)
	ax.set_xticks(np.r_[XO,leads] if obs else leads)
	ax.set_xticklabels((["Obs."] if obs else [])+[str(l) for l in leads])
	ax.set_xlabel("Forecast lead month")
def style(axs,letters,y0=0):
	for ax,l in zip(axs,letters):
		if ax.name!="rectilinear" or l=="a":
			pass
		ax.spines[["top","right"]].set_visible(False)
		ax.grid(axis="y",color="0.92",lw=0.5)
		ax.text(-0.02,1.04,l,transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
def skill_axis(ax):
	ax.set_ylim(0,1.02)
	ax.set_yticks(np.arange(0,1.01,0.2))
	ax.axhline(0,color="0.6",lw=0.5)
clim_h=Line2D([],[],color="0.3",ls="--",lw=0.7)

#### SI figure: temporal and spatial skill, two thresholds each ####
DS=pd.read_csv(D + "dhw_vs_clim.csv")
BB30=pd.read_csv(OUT + "t30/skill_vs_clim.csv")
rows=[("DHW ≥ 4",pd.read_csv(D + "dhw_within_site_sedi.csv"),DS,"dhw",DS,"sedi_k"),
	("Bleaching ≥ 30%",pd.read_csv(OUT + "t30/within_site_sedi.csv"),pd.read_csv(OUT + "t30/within_season_roc.csv"),"bl",BB30,"sedi_P2")]
fig,axs=plt.subplots(2,3,figsize=(WIDTH,4.4))
for i,(lab,T,S,kind,AGG,met) in enumerate(rows):
	panel(axs[i,0],AGG,"stratum",["El Nino","non-El Nino"],met,obs=kind=="bl")
	panel(axs[i,0],AGG,"stratum",["All"],met,obs=kind=="bl")
	axs[i,0].set_ylabel(lab + "\naggregate skill (SEDI" + ", tuned k" + ")")
	ax=axs[i,1]
	if kind=="dhw":
		panel(ax,T,"region",[r for r in regions if (T.region==r).any()],obs=False,clim=False,lw=1.0)
		panel(ax,T,"region",["All"],obs=False,clim=False,lw=1.8,lab={"All":"Pooled"})
		ax.set_ylabel(lab + "\ntemporal skill (within-cell SEDI)")
		panel(axs[i,2],S,"stratum",["All"],"sedi_within_month",obs=False,lab={"All":"Within month"})
		panel(axs[i,2],S,"stratum",["All"],"sedi_within",obs=False,col={"All":SCALE2},lab={"All":"Within province-month"})
		axs[i,2].set_ylabel(lab + "\nspatial skill (within-month SEDI)")
	else:
		panel(ax,T,"region",[r for r in bleach_regions if (T.region==r).any()],clim=False,test=False,lw=1.0)
		panel(ax,T,"region",["All"],clim="clim" in T,lw=1.8,lab={"All":"Pooled"})
		ax.set_ylabel(lab + "\ntemporal skill (within-site SEDI)")
		panel(axs[i,2],S,"stratum",["All"],"sedi_within_season_global",lab={"All":"Within season"})
		panel(axs[i,2],S,"stratum",["All"],"sedi_within_season",col={"All":SCALE2},lab={"All":"Within province-season"})
		axs[i,2].set_ylabel(lab + "\nspatial skill (within-season SEDI)")
	for ax in axs[i]:
		skill_axis(ax)
	h_,l_=axs[i,2].get_legend_handles_labels()
	axs[i,2].legend(h_+[clim_h],l_+["Climatology"],frameon=False,loc="lower left",fontsize=5.5)
style(axs.ravel(),"abcdef")
fig.legend([Line2D([],[],color=scol[s_],lw=1.2,marker="o",ms=3) for s_ in scol]+[clim_h]+[Line2D([],[],color="k",lw=1.6)]+[Line2D([],[],color=rcol[r],lw=1.0) for r in regions],
	[slab[s_] + (" (aggregate)" if s_=="All" else "") for s_ in scol]+["Climatology"]+["Pooled (temporal)"]+[rlab[r] for r in regions],
	frameon=False,loc="lower center",ncol=6,fontsize=6,handlelength=1.3,columnspacing=1.0)
fig.tight_layout(rect=(0,0.09,1,1),h_pad=0.8,w_pad=1.5)
fn=FIG + "skill_breakdown_SI.png"
fig.savefig(fn,dpi=300)
print("Saved",fn)
