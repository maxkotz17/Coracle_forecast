import sys
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.collections import LineCollection
from coracle_utils import hindcast_only
from skillplots import leads,regions,rlab,rcol
apply_figstyle()

#Main "forecast system skill" figure, new baseline (PLAN_aerial_baseline.md, Stage 3; replaces 33 for the paper).
#Layout (user decision 2026-10-29): a alone on top; b-d DHW; e-g bleaching.
# a: global % of reef cells with DHW >= 4, observed vs each initialization's 7-month trajectory (as 33)
# b: anomaly correlation of the regional % of cells with DHW >= 4 (24), globally and per region, all target months
# c, d: SEDI (>= 50% of members) and ROC area of forecast DHW >= 4, cell level, all / El Nino / non-El Nino target months
#    (58; dashed in d: climatological ROC reference of 32)
# e: SEDI of the regionally tuned bleaching (>= 10%) rule (41), all / El Nino / non-El Nino surveys
# f, g: SEDI of the regionally tuned rule and ROC area of the forecast probability (fraction of 1000 realisations; 47) per
#    impact region with a bleaching model, El Nino windows only (user 2026-10-30; all years: 54 regions); leave-one-year-out regional impact models of <spec>; lead 0 =
#    observed DHW; dashed in g: climatological reference per region
# h-j: as e-g for bleaching >= 40% (user 2026-10-30; 41/47/56 <spec> t40), regions whose fitted response reaches 40%
#Filled markers (default): skill significantly better than random forecasts (year-shuffled; 59 for b, 58 for c-d, 56 for e-g;
#Jacox et al. 2022); SEDI also > 0. No intervals (leave-one-year-out point estimates). Y axes from no skill to perfect
#(0-1; ROC 0.5-1).
#Usage: python 60_plot_skill_overview_v2.py [spec, default v2_mixed] -> figs/hindcast_validation/<spec>/skill_overview.png

SPEC=sys.argv[1] if len(sys.argv)>1 and not sys.argv[1].startswith("sig=") and sys.argv[1]!="allyears" else "v2_mixed"
#Bleaching significance (filled markers): "sig=obs" random-year exposure (72 staged, random_year_obs_significance.csv),
#"sig=full" random exposure + random regional impact model (survey-weighted draws, random_year_full_significance.csv), "sig=full_uniform"
#the same with uniform draws of the regional model (user 2026-10-30), "sig=clim" paired year-swap test against the flat
#leave-one-year-out climatology (75 for bleaching, 76 for DHW c-d, dashed lines = that climatology; user 2026-11-01: main),
#default: year shuffle (56)
SIGNAME=next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("sig=")),None)
SIGFILE={"obs":"random_year_obs_significance.csv","full":"random_year_full_significance.csv",
	"full_uniform":"random_year_full_uniform_significance.csv","clim":"skill_vs_clim.csv",None:"shuffle_significance.csv"}[SIGNAME]
SIGSUF="" if SIGNAME is None else "_sig-" + SIGNAME
#"allyears": regional bleaching panels (f-g, i-j) over all years instead of El Nino windows (user 2026-10-30) -> *_allyears
ALLY="allyears" in sys.argv[1:]
SIGSUF+="_allyears" if ALLY else ""

OUT="model_outputs/" + SPEC + "/"
D="data/skill/"
G=hindcast_only(pd.read_csv(D + "global_pct_by_init.csv",parse_dates=["init","target"]))
G=G[G.threshold==4]
A=pd.read_csv(D + "skill_regional_pct.csv")
#Panel b: all target months (anomaly correlation suits the full time series, user 2026-10-30); bleaching regional panels
#(f-g, i-j): El Nino windows only
A=A[(A.threshold==4)&(A.stratum=="all")]
AS=pd.read_csv(D + "anomcorr_shuffle_significance.csv")
AS=AS[AS.stratum=="all"].set_index(["region","lead_month"])
Rd=pd.read_csv(D + "dhw_roc.csv")
Rd=Rd[Rd.threshold==4]
DS=pd.read_csv(D + ("dhw_vs_clim.csv" if SIGNAME=="clim" else "dhw_shuffle_significance.csv"))
def bleach_inputs(o):
	"""Bleaching scores of 41/47/56 in folder o: probabilistic ROC (Q), regional and pooled tuned-k scores, significance."""
	Q=pd.read_csv(o + "probabilistic_bleaching.csv")
	AR=pd.read_csv(o + "bleaching_agreement_scores_by_region.csv")
	AS_=pd.read_csv(o + "bleaching_agreement_scores.csv")
	return (Q[Q.baseline=="Zero"],AR[AR.rule=="Tuned k (regional)"],AS_[AS_.rule=="Tuned k (regional)"],
		pd.read_csv(o + SIGFILE).set_index(["stratum","lead","metric"]))

def line(ax,x,v,sig,c,lab,lw=1.2,zorder=2):
	ax.plot(x,v,color=c,lw=lw,label=lab,zorder=zorder)
	ax.scatter(x,v,s=9,color=c,facecolors=np.where(sig,c,"white"),linewidths=0.8,zorder=zorder+1)

fig=plt.figure(figsize=(WIDTH,9.9))
#Row 3 (thin, empty): shared region legend of b and the bleaching rows
gs=gridspec.GridSpec(5,3,figure=fig,height_ratios=[1.05,1,0.01,1,1],hspace=0.42,wspace=0.42,left=0.07,right=0.95,top=0.975,bottom=0.045)
axa=fig.add_subplot(gs[0,:])
axb,axc,axd=[fig.add_subplot(gs[1,k]) for k in range(3)]
axe,axf,axg=[fig.add_subplot(gs[3,k]) for k in range(3)]
axh,axi,axj=[fig.add_subplot(gs[4,k]) for k in range(3)]

#### a: time series (as 33) ####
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

#### b: anomaly correlation ####
for k in ["Global"]+regions:
	d=A[A.region==k].sort_values("lead_month")
	sig=np.array([bool(AS.significant.get((k,l),False)) for l in d.lead_month])
	line(axb,d.lead_month,d.anom_corr,sig,"k" if k=="Global" else rcol[k],"Global" if k=="Global" else rlab[k],
		lw=1.8 if k=="Global" else 1.1,zorder=3 if k=="Global" else 2)
axb.set_xticks(leads)
axb.set_xlabel("Forecast lead month")
axb.set_ylabel("Anomaly correlation (% cells DHW ≥ 4)")
#(region legend shared with f and g, below)

#### c, d: DHW SEDI and ROC ####
scol={"All":"k","El Nino":"#eb6834","non-El Nino":"#1baf7a"}
slab={"All":"All","El Nino":"El Niño","non-El Nino":"Non-El Niño"}
for ax,m,yl in [(axc,"sedi","SEDI (DHW ≥ 4)"),(axd,"roc","ROC area (DHW ≥ 4)")]:
	for k in scol:
		d=DS[(DS.stratum==k)&(DS.metric==m)].sort_values("lead")
		sig=d.significant.values&((d.value>0).values if m=="sedi" else True)
		line(ax,d.lead,d.value,sig,scol[k],slab[k])
		if m=="roc" or SIGNAME=="clim":
			if SIGNAME=="clim":
				ax.axhline(d.clim.iloc[0],color=scol[k],ls="--",lw=0.7)
			else:
				c=Rd[(Rd.source=="clim")&(Rd.stratum==k)&(Rd.lead_month==1)]
				if len(c):
					ax.axhline(c.auc.iloc[0],color=scol[k],ls="--",lw=0.7)
	ax.set_xticks(leads)
	ax.set_xlabel("Forecast lead month")
	ax.set_ylabel(yl)
axc.legend(frameon=False,loc="lower left",fontsize=6)

#### e-g (>= 10%) and h-j (>= 40%): bleaching ####
X=np.arange(0,8)
def xaxis(ax,yl):
	ax.set_xticks(X)
	ax.set_xticklabels(["Obs."]+[str(l) for l in leads])
	ax.set_xlabel("Forecast lead month")
	ax.set_ylabel(yl)
from skillplots import bleach_regions,rlab,rcol
def bleach_row(axes,o,thr):
	Q,AR,AS_,SH=bleach_inputs(o)
	ax1,ax2,ax3=axes
	for k in scol:
		d=AS_[(AS_.stratum==k)&(AS_.metric=="sedi")].set_index("lead").value.reindex(X)
		sig=np.array([bool(SH.significant.get((k,l,"sedi_P2"),False)) and d.get(l,np.nan)>0 for l in X])
		line(ax1,X,d.values,sig,scol[k],slab[k])
		if SIGNAME=="clim":
			ax1.axhline(SH.clim.get((k,1,"sedi_P2"),np.nan),color=scol[k],ls="--",lw=0.7)
	xaxis(ax1,"SEDI (bleaching ≥ " + str(thr) + "%)")
	ax1.legend(frameon=False,loc="lower left",fontsize=6)
	for r in bleach_regions:
		k=r if ALLY else r + "|El Nino"
		if not (AR.group==k).any():
			continue   #region not evaluated at this threshold (fitted response below it, or < 10 events)
		c=rcol[r]
		d=AR[(AR.group==k)&(AR.metric=="sedi")].set_index("lead").value.reindex(X)
		sig=np.array([bool(SH.significant.get((k,l,"sedi_P2"),False)) and d.get(l,np.nan)>0 for l in X])
		line(ax2,X,d.values,sig,c,rlab[r])
		if SIGNAME=="clim":
			ax2.axhline(SH.clim.get((k,1,"sedi_P2"),np.nan),color=c,ls="--",lw=0.7)
		d=Q[(Q.stratum==k)&(Q.metric=="roc")].set_index("lead")
		sig=np.array([bool(SH.significant.get((k,l,"roc"),False)) for l in X])
		line(ax3,X,d.value.reindex(X).values,sig,c,rlab[r])
		ax3.axhline(SH.clim.get((k,1,"roc"),np.nan) if SIGNAME=="clim" else d.value.get(-1,np.nan),color=c,ls="--",lw=0.7)
	xaxis(ax2,"SEDI (bleaching ≥ " + str(thr) + "%)" + ("" if ALLY else ", El Niño"))
	xaxis(ax3,"ROC area (bleaching ≥ " + str(thr) + "%)" + ("" if ALLY else ", El Niño"))
bleach_row((axe,axf,axg),OUT,10)
bleach_row((axh,axi,axj),OUT + "t40/",40)
for ax in [axc,axe,axf,axh,axi]:
	ax.axhline(0,color="0.6",lw=0.5)
#Shared region legend of b (Global + all impact regions) and f, g (regions with a bleaching model), between the rows
from matplotlib.lines import Line2D
from skillplots import regions as all_regions
lax=fig.add_subplot(gs[2,:])
lax.axis("off")
h=[Line2D([],[],color="k",lw=1.6)]+[Line2D([],[],color=rcol[r],lw=1.2) for r in all_regions]
lax.legend(h,["Global"]+[rlab[r] for r in all_regions],frameon=False,loc="center",ncol=5,fontsize=6,handlelength=1.4,columnspacing=1.2)
#Climatology reference (dashed, in each stratum's / region's colour) labelled in the ROC panels
from matplotlib.lines import Line2D
clim=[Line2D([],[],color="0.3",ls="--",lw=0.7)]
axd.legend(clim,["Climatology"],frameon=False,loc="lower left",fontsize=6)
for ax in [axg,axj]:
	ax.legend(clim,["Climatology"],frameon=False,loc="upper right",fontsize=6)
#Common skill scale (user 2026-10-29): no skill to perfect, i.e. 0-1 for anomaly correlation and SEDI, 0.5-1 for ROC area
for ax in [axb,axc,axe,axf,axh,axi]:
	ax.set_ylim(0,1.02)
for ax in [axd,axg,axj]:
	ax.set_ylim(0.5,1.01)

for ax in [axa,axb,axc,axd,axe,axf,axg,axh,axi,axj]:
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
for i,ax in enumerate([axa,axb,axc,axd,axe,axf,axg,axh,axi,axj]):
	ax.text(-0.02 if i>0 else -0.01,1.04,"abcdefghij"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
import os
os.makedirs("figs/hindcast_validation/" + SPEC,exist_ok=True)
fig.savefig("figs/hindcast_validation/" + SPEC + "/skill_overview" + SIGSUF + ".png",dpi=300)
print("Saved figs/hindcast_validation/" + SPEC + "/skill_overview" + SIGSUF + ".png")
