import sys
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
from skillplots import leads,regions,rlab,rcol
apply_figstyle()

#Main "forecast system skill" figure (Figure 1; replaces 33 for the paper). Layout (user 2026-11-01): a alone on top, then
#one DHW row and one bleaching row with the same three levels: overall skill, timing, which reefs within a region-season.
# a: global % of reef cells with DHW >= 4, observed vs each initialization's 7-month trajectory (as 33)
# b: SEDI of forecast DHW >= 4, cell level, rule p >= k with k tuned per region and lead (76), all / El Nino / non-El Nino
# c: SEDI within cell-months (timing at individual cells; see SITE below), globally and per region
# d: spatial skill, SEDI within target months over all provinces and within province-months (observed number of cells with
#    DHW >= 4 called yes from the top of p; 76), all months (user 2026-11-03; El Nino strata in the SI, 77/78)
# e: SEDI of the regionally tuned bleaching (>= 10%) rule (75), all / El Nino / non-El Nino surveys
# f: SEDI within sites (timing at individual reefs), pooled and per region
# g: as d for bleaching: SEDI within seasons and within province-seasons (75)
#Y-axis labels (user 2026-11-03): aggregate / temporal / spatial hindcast skill
#Bleaching: leave-one-year-out regional impact models of <spec>; lead 0 = observed DHW.
#Filled markers: significantly better than the flat leave-one-year-out climatology (paired year-swap permutation, one-sided
#95th percentile; 75/76) or, for c and f, than zero (years / seasons permuted within region; anomcorr c: year-shuffled
#forecasts, 59); SEDI also > 0. Dashed: the climatology (b, d, e, g). Y axes from no skill to perfect.
#Usage: python 60_plot_skill_overview_v2.py [spec, default v2_mixed] [anomcorr] -> figs/hindcast_validation/<spec>/skill_overview.png

SPEC=next((a for a in sys.argv[1:] if a not in ("anomcorr","four")),"v2_mixed")
#"four" (user 2026-11-04, trial): four columns in the DHW and bleaching rows: anomaly correlation (59 / 75 pooled), aggregate
#SEDI, within-cell / within-site SEDI, within-month / within-season SEDI -> skill_overview_four.png
FOUR="four" in sys.argv[1:]
#c, f (main, user 2026-11-01): timing at individual sites, SEDI within cell x calendar month over years (76) / within
#sites over seasons (75; one value per site-season, so the seasonal cycle is mostly removed, but part of the skill may
#reflect the survey month) against zero, pooled (with test) and per region (DHW with tests: 40 years x 12 months, no
#year > 23% of events; bleaching without: a few seasons hold most events). "anomcorr": anomaly correlations instead
#(c: regional % of cells, 59; f: region-season mean % bleached, 75) -> skill_overview_anomcorr.png
SITE="anomcorr" not in sys.argv[1:] or FOUR
OUT="model_outputs/" + SPEC + "/"
D="data/skill/"
G=hindcast_only(pd.read_csv(D + "global_pct_by_init.csv",parse_dates=["init","target"]))
G=G[G.threshold==4]
A=pd.read_csv(D + "skill_regional_pct.csv")
A=A[(A.threshold==4)&(A.stratum=="all")]
AS=pd.read_csv(D + "anomcorr_shuffle_significance.csv")
AS=AS[AS.stratum=="all"].set_index(["region","lead_month"])
DS=pd.read_csv(D + "dhw_vs_clim.csv")
BB=pd.read_csv(OUT + "skill_vs_clim.csv")
TT=pd.read_csv(OUT + "timing_anomcorr.csv")
WW=pd.read_csv(OUT + "within_season_roc.csv")
scol={"All":"k","El Nino":"#eb6834","non-El Nino":"#1baf7a"}
slab={"All":"All","El Nino":"El Niño","non-El Nino":"Non-El Niño"}
X=np.arange(0,8)
XO=-0.6 if FOUR else 0     #x position of the observed-DHW point (separated from lead 1 in the narrower four-column panels)

def line(ax,x,v,sig,c,lab,lw=1.2,zorder=2):
	ax.plot(x,v,color=c,lw=lw,label=lab,zorder=zorder)
	ax.scatter(x,v,s=9,color=c,facecolors=np.where(sig,c,"white"),linewidths=0.8,zorder=zorder+1)
def panel(ax,T,key,groups,metric=None,obs=True,clim=True,test=True,lw=1.2,col=None,lab=None):
	"""Value by lead per group, filled = significant (SEDI also > 0); climatology dashed (its lead-1 value)."""
	for g in groups:
		d=T[(T[key]==g)&((T.metric==metric) if metric else True)].set_index("lead").reindex(X if obs else leads)
		c=(col or {}).get(g,scol.get(g,rcol.get(g,"k")))
		sig=d.significant.fillna(False).values.astype(bool) if test else np.ones(len(d),bool)
		if metric and metric.startswith("sedi"):
			sig&=(d.value>0).values
		line(ax,np.where(d.index==0,XO,d.index),d.value.values,sig,c,(lab or {}).get(g,slab.get(g,rlab.get(g,g))),lw=lw,zorder=3 if lw>1.2 else 2)
		if clim:
			ax.axhline(d.clim.get(1,np.nan),color=c,ls="--",lw=0.7,zorder=0)
	ax.set_xticks(np.r_[XO,leads] if obs else leads)
	if obs:
		ax.set_xticklabels(["Obs."]+[str(l) for l in leads])
	ax.set_xlabel("Forecast lead month")

fig=plt.figure(figsize=(WIDTH,5.9 if FOUR else 6.9))     #four: lower rows shorter, panels closer to square (user 2026-11-04)
#Row 3 (thin, empty): region legend of c
NC=4 if FOUR else 3
gs=gridspec.GridSpec(4,NC,figure=fig,height_ratios=[1.35,1,0.01,1] if FOUR else [1.05,1,0.01,1],hspace=0.5 if FOUR else 0.45,wspace=0.62 if FOUR else 0.55,
	left=0.07 if FOUR else 0.085,right=0.955 if FOUR else 0.95,top=0.97,bottom=0.075 if FOUR else 0.065)
axa=fig.add_subplot(gs[0,:])
row1=[fig.add_subplot(gs[1,k]) for k in range(NC)]
row2=[fig.add_subplot(gs[3,k]) for k in range(NC)]
axb,axc,axd=row1[-3:]
axe,axf,axg=row2[-3:]
axcA,axfA=(row1[0],row2[0]) if FOUR else (axc,axf)     #anomaly-correlation panels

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

#### b-d: DHW >= 4 ####
#"All" drawn last (on top): the aggregate picture is the main message (user 2026-11-03); legend keeps the order All first
panel(axb,DS,"stratum",["El Nino","non-El Nino"],"sedi_k",obs=False)
panel(axb,DS,"stratum",["All"],"sedi_k",obs=False)
axb.set_ylabel("Aggregate hindcast skill\n(SEDI of DHW ≥ 4)")
if SITE:
	DT=pd.read_csv(D + "dhw_within_site_sedi.csv")
	panel(axc,DT,"region",[r for r in regions if (DT.region==r).any()],obs=False,clim=False,lw=1.1)
	panel(axc,DT,"region",["All"],obs=False,clim=False,lw=1.8)
	axc.set_ylabel("Temporal hindcast skill\n(within-cell SEDI of DHW ≥ 4)")
for k in (["Global"]+regions if (FOUR or not SITE) else []):
	d=A[A.region==k].sort_values("lead_month")
	sig=np.array([bool(AS.significant.get((k,l),False)) for l in d.lead_month])
	line(axcA,d.lead_month,d.anom_corr,sig,"k" if k=="Global" else rcol[k],"Global" if k=="Global" else rlab[k],
		lw=1.8 if k=="Global" else 1.1,zorder=3 if k=="Global" else 2)
for ax in {axc,axcA}:
	ax.set_xticks(leads)
	ax.set_xlabel("Forecast lead month")
if FOUR or not SITE:
	axcA.set_ylabel(("Regional" if FOUR else "Temporal") + " hindcast skill\n(anomaly corr. of % cells DHW ≥ 4)")
#d, g (user 2026-11-03): spatial skill at two scales, all months / surveys: within months / seasons over all provinces
#(which reefs anywhere, incl. which provinces; black) and within province-months / -seasons (which reefs within a province)
SCALE2="#8e5cc2"
panel(axd,DS,"stratum",["All"],"sedi_within_month",obs=False,lab={"All":"Within month"})
panel(axd,DS,"stratum",["All"],"sedi_within",obs=False,col={"All":SCALE2},lab={"All":"Within province-month"})
axd.set_ylabel("Spatial hindcast skill\n(within-month SEDI of DHW ≥ 4)")

#### e-g: bleaching >= 10% ####
panel(axe,BB,"stratum",["El Nino","non-El Nino"],"sedi_P2")
panel(axe,BB,"stratum",["All"],"sedi_P2")
axe.set_ylabel("Aggregate hindcast skill\n(SEDI of bleaching ≥ 10%)")
if SITE:
	from skillplots import bleach_regions
	BT=pd.read_csv(OUT + "within_site_sedi.csv")
	panel(axf,BT,"region",[r for r in bleach_regions if (BT.region==r).any()],clim=False,test=False,lw=1.1)
	#dashed: all-years climatology of the global pool (user 2026-11-03; ranks a site's seasons only by the survey month); in c
	#the within-cell climatology is zero by construction (one value per cell and calendar month), so no line
	panel(axf,BT,"region",["All"],clim="clim" in BT,lw=1.8)
	axf.legend([Line2D([],[],color="k",ls="--",lw=0.7)],["Climatology (global)"],frameon=False,loc="lower left",fontsize=6)
	axf.set_ylabel("Temporal hindcast skill\n(within-site SEDI of bleaching ≥ 10%)")
if FOUR or not SITE:
	panel(axfA,TT,"region",["All"],clim=False,lw=1.8)
	axfA.set_ylabel(("Regional" if FOUR else "Temporal") + " hindcast skill\n(anomaly corr. of % bleached)")
panel(axg,WW,"stratum",["All"],"sedi_within_season_global",lab={"All":"Within season"})
panel(axg,WW,"stratum",["All"],"sedi_within_season",col={"All":SCALE2},lab={"All":"Within province-season"})
axg.set_ylabel("Spatial hindcast skill\n(within-season SEDI of bleaching ≥ 10%)")

#Province legend of c (Global + all coral reef provinces), between the rows
lax=fig.add_subplot(gs[2,:])
lax.axis("off")
h=[Line2D([],[],color="k",lw=1.6)]+[Line2D([],[],color=rcol[r],lw=1.2) for r in regions]
lax.legend(h,["Global"]+[rlab[r] for r in regions],frameon=False,loc="center",ncol=5,fontsize=6,handlelength=1.4,columnspacing=1.2)
clim=[Line2D([],[],color="0.3",ls="--",lw=0.7)]
for ax,loc in [(axb,"lower left"),(axe,"upper right")]:
	h_,l_=ax.get_legend_handles_labels()
	h_,l_=h_[-1:]+h_[:-1],l_[-1:]+l_[:-1]
	ax.legend(h_+clim,l_+["Climatology"],frameon=False,loc="lower left" if FOUR else loc,fontsize=5.5 if FOUR else 6,ncol=2 if FOUR else 1,
		columnspacing=0.6,handlelength=1.0 if FOUR else 2,handletextpad=0.4 if FOUR else 0.8,borderaxespad=0.2)
axb.legend_.set_bbox_to_anchor((0,-0.03))
if FOUR:
	axe.legend_.set_bbox_to_anchor((0,-0.03))
	#h: label the dashed line directly (a legend sits on the line in the shorter panel)
	axf.legend_.remove()
	cl=BT[(BT.region=="All")&(BT.lead==1)]["clim"].iloc[0]
	axf.text(0.02,cl+0.025,"Climatology (global)",transform=axf.get_yaxis_transform(),ha="left",va="bottom",fontsize=5.5)
for ax in [axd,axg]:
	h_,l_=ax.get_legend_handles_labels()
	ax.legend(h_+clim,l_+["Climatology"],frameon=False,loc="lower left",fontsize=6)
#Common skill scale: no skill to perfect (0-1)
AX=[axa]+row1+row2
for ax in AX[1:]:
	ax.set_ylim(0,1.02)
	ax.set_yticks(np.arange(0,1.01,0.2))
	ax.axhline(0,color="0.6",lw=0.5)
for i,ax in enumerate(AX):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.02 if i>0 else -0.01,1.04,"abcdefghi"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
#four: shorter second lines of the y labels (narrower, shorter panels)
if FOUR:
	for ax,lab in zip(row1+row2,["(anomaly corr., DHW ≥ 4)","(SEDI, DHW ≥ 4)","(within-cell SEDI, DHW ≥ 4)","(within-month SEDI, DHW ≥ 4)",
		"(anomaly corr., bleaching)","(SEDI, bleaching ≥ 10%)","(within-site SEDI, bleaching ≥ 10%)","(within-season SEDI, bleaching ≥ 10%)"]):
		ax.set_ylabel(ax.get_ylabel().split("\n")[0] + "\n" + lab)
import os
os.makedirs("figs/hindcast_validation/" + SPEC,exist_ok=True)
fn="figs/hindcast_validation/" + SPEC + "/skill_overview" + ("_four" if FOUR else "" if SITE else "_anomcorr") + ".png"
fig.savefig(fn,dpi=300)
print("Saved",fn)
