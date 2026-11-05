import sys
import os
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from coracle_utils import hindcast_only
from skillplots import leads,regions,rlab,rcol,bleach_regions
apply_figstyle()

#Final skill figures (user 2026-11-05; simplifications of 60's skill_overview_four), styles and tests as 60:
#Main (skill_overview_main.png): a global % of reef cells with DHW >= 4, observed vs every initialisation's trajectory; below,
# one row: b anomaly correlation of the regional % of cells with DHW >= 4 (59; Global and provinces) | c aggregate SEDI of DHW >= 4,
# tuned-k rule (76; all / El Nino / non-El Nino, climatology dashed) | d anomaly correlation of region-season mean % bleached
# (75, pooled) | e aggregate SEDI of bleaching >= 10%, tuned-k rule (75).
#SI (skill_breakdown_SI.png): temporal (left: within-cell SEDI over years, 76 / within-site SEDI over seasons, 75; pooled and
# per province) and spatial skill (right: SEDI within target months / seasons over all provinces, black, and within
# province-months / -seasons, purple; climatology dashed) for DHW >= 4, DHW >= 8 (76 t8), bleaching >= 10% and >= 30% (75 t30;
# frequency-matched: in every group the observed number of events is called from the top of the score (DHW: member
# fraction >= threshold; bleaching: mean predicted bleaching, the same score at both thresholds), so no k is used; 30%: no
# N. & E. Coral Triangle line). Filled = significant (one-sided 95th percentile: vs the flat
# leave-one-year-out climatology for b-e and the spatial panels, vs zero for the temporal ones; per-province bleaching timing
# without a test, as 60).
#Usage: python 94_plot_skill_figures.py [spec, default v2_mixed] -> figs/hindcast_validation/<spec>/skill_overview_main.png,
#skill_breakdown_SI.png

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
OUT="model_outputs/" + SPEC + "/"
D="data/skill/"
FIG="figs/hindcast_validation/" + SPEC + "/"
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

#### Main figure ####
G=hindcast_only(pd.read_csv(D + "global_pct_by_init.csv",parse_dates=["init","target"]))
G=G[G.threshold==4]
A=pd.read_csv(D + "skill_regional_pct.csv")
A=A[(A.threshold==4)&(A.stratum=="all")]
AS=pd.read_csv(D + "anomcorr_shuffle_significance.csv")
AS=AS[AS.stratum=="all"].set_index(["region","lead_month"])
DS=pd.read_csv(D + "dhw_vs_clim.csv")
BB=pd.read_csv(OUT + "skill_vs_clim.csv")
TT=pd.read_csv(OUT + "timing_anomcorr.csv")
fig=plt.figure(figsize=(WIDTH,4.6))
gs=gridspec.GridSpec(3,4,figure=fig,height_ratios=[1.25,1,0.16],hspace=0.55,wspace=0.55,left=0.09,right=0.95,top=0.96,bottom=0.04)
axa=fig.add_subplot(gs[0,:])
t0,t1=pd.Timestamp("2005-01-01"),pd.Timestamp("2025-12-01")
cmap=plt.get_cmap("viridis_r",7)
segs,cols=[],[]
for init,d in G[(G.init>=t0)&(G.target<=t1)].groupby("init"):
	d=d.sort_values("lead_month")
	x=matplotlib.dates.date2num(d.target)
	y=d.fc_pct.values
	for k in range(len(x)-1):
		segs.append([(x[k],y[k]),(x[k+1],y[k+1])])
		cols.append(cmap(d.lead_month.values[k+1]-1))
axa.add_collection(LineCollection(segs,colors=cols,linewidths=0.6,alpha=0.8))
O=G[(G.target>=t0)&(G.target<=t1)].drop_duplicates("target").sort_values("target")
axa.plot(O.target,O.obs_pct,color="k",lw=1.4,zorder=3,label="Observed (CoralTemp)")
axa.set_xlim(t0,t1)
axa.set_ylim(0,None)
axa.set_ylabel("Reef cells with DHW ≥ 4 (%)")
axa.legend(frameon=False,loc="upper left")
sm=plt.cm.ScalarMappable(cmap=cmap,norm=matplotlib.colors.BoundaryNorm(np.arange(0.5,8.5),7))
cb=fig.colorbar(sm,ax=axa,fraction=0.02,pad=0.01,ticks=leads,aspect=15)
cb.set_label("Forecast lead month")
axb,axc,axd,axe=[fig.add_subplot(gs[1,k]) for k in range(4)]
for k in ["Global"]+regions:
	d=A[A.region==k].sort_values("lead_month")
	sig=np.array([bool(AS.significant.get((k,l),False)) for l in d.lead_month])
	line(axb,d.lead_month,d.anom_corr,sig,"k" if k=="Global" else rcol[k],"Global" if k=="Global" else rlab[k],
		lw=1.8 if k=="Global" else 1.0,zorder=3 if k=="Global" else 2)
axb.set_xticks(leads)
axb.set_xlabel("Forecast lead month")
axb.set_ylabel("DHW ≥ 4\nanomaly correlation")
panel(axc,DS,"stratum",["El Nino","non-El Nino"],"sedi_k",obs=False)
panel(axc,DS,"stratum",["All"],"sedi_k",obs=False)
axc.set_ylabel("DHW ≥ 4\naggregate SEDI")
panel(axd,TT,"region",["All"],clim=False,lw=1.8)
axd.set_ylabel("Bleaching\nanomaly correlation")
panel(axe,BB,"stratum",["El Nino","non-El Nino"],"sedi_P2")
panel(axe,BB,"stratum",["All"],"sedi_P2")
axe.set_ylabel("Bleaching ≥ 10%\naggregate SEDI")
for ax in (axb,axc,axd,axe):
	skill_axis(ax)
style([axa,axb,axc,axd,axe],"abcde")
#Legends (figure level, below the row): provinces (b) and strata + climatology (c, e)
fig.legend([Line2D([],[],color="k",lw=1.6)]+[Line2D([],[],color=rcol[r],lw=1.1) for r in regions],["Global"]+[rlab[r] for r in regions],
	frameon=False,loc="lower center",bbox_to_anchor=(0.32,0.0),ncol=4,fontsize=6,handlelength=1.3,columnspacing=1.0)
fig.legend([Line2D([],[],color=scol[s_],lw=1.2,marker="o",ms=3) for s_ in scol]+[clim_h],[slab[s_] for s_ in scol]+["Climatology"],
	frameon=False,loc="lower center",bbox_to_anchor=(0.78,0.012),ncol=4,fontsize=6,handlelength=1.6,columnspacing=1.0)
fn=FIG + "skill_overview_main.png"
fig.savefig(fn,dpi=300)
print("Saved",fn)

#### SI figure: temporal and spatial skill, two thresholds each ####
if not os.path.exists(D + "dhw_vs_clim_t8.csv"):
	sys.exit("SI figure: run 76 t8 first (data/skill/dhw_vs_clim_t8.csv, dhw_within_site_sedi_t8.csv)")
rows=[("DHW ≥ 4",pd.read_csv(D + "dhw_within_site_sedi.csv"),pd.read_csv(D + "dhw_vs_clim.csv"),"dhw"),
	("DHW ≥ 8",pd.read_csv(D + "dhw_within_site_sedi_t8.csv"),pd.read_csv(D + "dhw_vs_clim_t8.csv"),"dhw"),
	("Bleaching ≥ 10%",pd.read_csv(OUT + "within_site_sedi.csv"),pd.read_csv(OUT + "within_season_roc.csv"),"bl"),
	("Bleaching ≥ 30%",pd.read_csv(OUT + "t30/within_site_sedi.csv"),pd.read_csv(OUT + "t30/within_season_roc.csv"),"bl")]
fig,axs=plt.subplots(4,2,figsize=(WIDTH*0.75,8.2))
for i,(lab,T,S,kind) in enumerate(rows):
	ax=axs[i,0]
	if kind=="dhw":
		panel(ax,T,"region",[r for r in regions if (T.region==r).any()],obs=False,clim=False,lw=1.0)
		panel(ax,T,"region",["All"],obs=False,clim=False,lw=1.8,lab={"All":"Pooled"})
		ax.set_ylabel(lab + "\ntemporal skill (within-cell SEDI)")
		panel(axs[i,1],S,"stratum",["All"],"sedi_within_month",obs=False,lab={"All":"Within month"})
		panel(axs[i,1],S,"stratum",["All"],"sedi_within",obs=False,col={"All":SCALE2},lab={"All":"Within province-month"})
		axs[i,1].set_ylabel(lab + "\nspatial skill (within-month SEDI)")
	else:
		#30%: no N. & E. Coral Triangle line (user 2026-11-05: its model never approaches 30%, A = 14%, so its ranking is noise)
		panel(ax,T,"region",[r for r in bleach_regions if (T.region==r).any() and not (lab.endswith("30%") and r=="Coral_Triangle_NE")],clim=False,test=False,lw=1.0)
		panel(ax,T,"region",["All"],clim="clim" in T,lw=1.8,lab={"All":"Pooled"})
		ax.set_ylabel(lab + "\ntemporal skill (within-site SEDI)")
		panel(axs[i,1],S,"stratum",["All"],"sedi_within_season_global",lab={"All":"Within season"})
		panel(axs[i,1],S,"stratum",["All"],"sedi_within_season",col={"All":SCALE2},lab={"All":"Within province-season"})
		axs[i,1].set_ylabel(lab + "\nspatial skill (within-season SEDI)")
	for ax in axs[i]:
		skill_axis(ax)
	h_,l_=axs[i,1].get_legend_handles_labels()
	axs[i,1].legend(h_+[clim_h],l_+["Climatology"],frameon=False,loc="lower left",fontsize=5.5)
style(axs.ravel(),"abcdefgh")
fig.legend([Line2D([],[],color="k",lw=1.6)]+[Line2D([],[],color=rcol[r],lw=1.0) for r in regions],["Pooled"]+[rlab[r] for r in regions],
	frameon=False,loc="lower center",ncol=4,fontsize=6,handlelength=1.3,columnspacing=1.0)
fig.tight_layout(rect=(0,0.05,1,1),h_pad=0.8,w_pad=1.5)
fn=FIG + "skill_breakdown_SI.png"
fig.savefig(fn,dpi=300)
print("Saved",fn)
