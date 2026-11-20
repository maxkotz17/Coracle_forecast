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
from skillplots import leads
apply_figstyle()

#Variant of Figure 1 (94's skill_overview_main) with the past-only validation (user 2026-11-19): leave-one-year-out (static bias
#adjustment 2002-2025) vs fully past-only (rolling expanding-window) hindcast skill as part of the main story.
# a  global % of reef cells with DHW >= 4, observed vs every initialisation (as 94)
# DHW >= 4 row:        b anomaly correlation by stratum (59, as 94) | c aggregate SEDI 1985-2026/04, static bias adjustment, 50% rule
#                      vs tuned k (76 sedi / sedi_k), LOYO climatology dashed, filled = significant (year-swap) | d hit rate of the same
#                      two rules (76 hit_rate_P1 / P2; no test) | e SEDI over 2016-2024: static product with LOYO k, rolling past-only
#                      50% rule (13 of 25 members) and tuned k (104 rolling; pooled contingency of the test years 2016-2024, so 2025
#                      is left out to match the bleaching row), LOYO and past-only climatologies dashed (no test)
# Bleaching >= 30% row: f anomaly correlation (75 pooled, as 94's d) | g aggregate SEDI 50% rule vs nested k (75 t30 P1 / P3) |
#                      h hit rate (P1 / P3) | i SEDI 2016-2024: static nested k, rolling past-only 50% rule and nested k (106 rolling)
#Argument l5yo (user 2026-11-20, the two independent hindcast tests): b-d and f-h from the leave-5-years-out bias adjustment with
#leave-one-year-out k, climatology and impact models (59 / 76 / 75 l5yo outputs) instead of the static bias adjustment; e and i
#unchanged (static main product in blue there) -> skill_overview_L5YO+pastonly.png
#Usage: python 108_plot_skill_overview_pastonly.py [spec, default v2_mixed] [l5yo] -> figs/hindcast_validation/<spec>/skill_overview_LOYO+pastonly.png

from coracle_utils import product_arg
SPEC=next((a for a in sys.argv[1:] if a!="l5yo"),"v2_mixed")
PRODUCT,PSUB=product_arg(sys.argv[1:])
OUT="model_outputs/" + SPEC + "/"
D="data/skill/"
OUTL=OUT + PSUB          #left panels (b-d, f-h)
DL=D + PSUB
FIG="figs/hindcast_validation/" + SPEC + "/"
os.makedirs(FIG,exist_ok=True)
P0,P1=2016,2024                     #common past-only test period of both rows
scol={"All":"k","El Nino":"#eb6834","non-El Nino":"#1baf7a"}
slab={"All":"All","El Nino":"El Niño","non-El Nino":"Non-El Niño"}
#forecast products: (colour, label)
PROD={"static_k":("k","Static bias adjustment, tuned k (main)"),"static_50":("0.6","Static bias adjustment, 50% rule"),
	"lo_k":("k","Leave-out, tuned k"),"lo_50":("0.6","Leave-out, 50% rule"),
	"roll_k":("#d62828","Rolling past-only, tuned k"),"roll_50":("#f4a261","Rolling past-only, 50% rule")}
if PSUB:
	PROD["static_k"]=("#2a78d6","Static bias adjustment, tuned k (main)")
LK,L50=("lo_k","lo_50") if PSUB else ("static_k","static_50")      #products of the left panels
XO=-0.6

def sedi(H,F):
	return (np.log(F)-np.log(H)-np.log(1-F)+np.log(1-H))/(np.log(F)+np.log(H)+np.log(1-F)+np.log(1-H))
def line(ax,x,v,c,sig=None,lw=1.2,zorder=2):
	"""Line by lead; markers (filled = significant) only where a test exists."""
	ax.plot(x,v,color=c,lw=lw,zorder=zorder)
	if sig is not None:
		ax.scatter(x,v,s=8,color=c,facecolors=np.where(sig,c,"white"),linewidths=0.7,zorder=zorder+1)
def xaxis(ax,obs):
	ax.set_xticks(np.r_[XO,leads] if obs else leads)
	ax.set_xticklabels((["Obs."] if obs else [])+[str(l) for l in leads])
	ax.set_xlabel("Forecast lead month")
def xpos(idx):
	idx=np.asarray(idx,float)
	return np.where(idx==0,XO,idx)
def static_panel(ax,T,metric,prod,test,obs):
	"""Static-bias-adjustment score by lead (stratum All) with its LOYO climatology (dashed)."""
	d=T[(T.stratum=="All")&(T.metric==metric)].set_index("lead").sort_index()
	if not obs:
		d=d[d.index>=1]
	c=PROD[prod][0]
	sig=None
	if test:
		sig=d.significant.astype("boolean").fillna(False).values.astype(bool)&(d.value>0).values
	line(ax,xpos(d.index),d.value.values,c,sig,lw=1.6 if prod==LK else 1.2,zorder=3 if prod==LK else 2)
	cl=d.clim.get(1,np.nan)
	if np.isfinite(cl):
		ax.axhline(cl,color=c,ls="--",lw=0.7,zorder=0)
def skill_axis(ax,lo=0):
	ax.set_ylim(lo,1.02)
	ax.set_yticks(np.arange(0 if lo>=0 else -0.2,1.01,0.2))
	ax.axhline(0,color="0.6",lw=0.5)

#### Inputs ####
G=hindcast_only(pd.read_csv(D + "global_pct_by_init.csv",parse_dates=["init","target"]))
G=G[G.threshold==4]
GR=pd.read_csv(D + "global_pct_recent.csv",parse_dates=["init","target"])
GR=GR[GR.threshold==4]
G=pd.concat([G[G.init<GR.init.min()],GR],ignore_index=True)
AS=pd.read_csv(DL + "anomcorr_shuffle_significance.csv")
AS=AS[AS.region=="Global"].set_index(["stratum","lead_month"])
DS=pd.read_csv(DL + "dhw_vs_clim.csv")
BB30=pd.read_csv(OUTL + "t30/skill_vs_clim.csv")
TT=pd.read_csv(OUTL + "timing_anomcorr.csv")
TS=pd.read_csv(OUTL + "timing_series.csv")                  #region-seasons of the bleaching anomaly correlation (75)
TT_Y0,TT_Y1=int(TS.season.min()),int(TS.season.max())
from coracle_utils import FORECAST_PROVINCES
SP=pd.read_parquet(OUTL + "survey_prob.parquet",columns=["Date_Year","region"])       #validation surveys (47 -> 75)
SP=SP[SP.region.isin(FORECAST_PROVINCES)]
BY0,BY1=int(SP.Date_Year.min()),int(SP.Date_Year.max())
#DHW rolling past-only (104): pool the per-year contingency counts of the test years P0-P1
R=pd.read_csv(D + "expanding/dhw_past_only.csv",dtype={"start_year":str})
R=R[(R.group=="Global")&(R.design=="rolling")&(R.start_year!="All")]
R=R[R.start_year.astype(int).between(P0,P1)].copy()
assert sorted(R.start_year.astype(int).unique())==list(range(P0,P1+1)),"DHW rolling: missing test years"
R["h"]=R.hit_rate*R.n_events
R["f"]=R.false_alarm_rate*(R.n-R.n_events)
RD=R.groupby(["system","lead"])[["h","f","n","n_events"]].sum()
RD["sedi"]=sedi(RD.h/RD.n_events,RD.f/(RD.n-RD.n_events))
RD=RD.sedi.unstack(0)
DHW_ROLL={"static_k":"Main (LOYO)","roll_50":"Past-only (50%)","roll_k":"Past-only"}
DHW_CLIM={"static_k":"Main clim (LOYO)","roll_k":"Past-only clim"}
#Bleaching rolling past-only (106): pooled row over the test years (surveys to 2024)
RB=pd.read_csv("model_outputs/past_only/bleaching_rolling.csv")
RB=RB[(RB.row=="All")&(RB.design=="rolling")]
yb=pd.read_csv("model_outputs/past_only/bleaching_rolling.csv")
yb=sorted(int(r) for r in yb[(yb.design=="rolling")&(yb.row!="All")].row.unique())
assert (yb[0],yb[-1])==(P0,P1),"bleaching rolling: test years " + str(yb)
RB=RB.pivot_table(index="lead",columns="variant",values="sedi")
BL_ROLL={"static_k":"LOYO mixed (main)","roll_50":"Past-only mixed (50%)","roll_k":"Past-only mixed"}
BL_CLIM={"static_k":"LOYO mixed clim","roll_k":"Past-only clim"}

#### Figure ####
#Vertical layout in inches (user 2026-11-19): a | gap (a's ticks, row title, braces) | DHW row | gap (x labels, title, braces) |
#bleaching row | x labels + legend
HIN=[1.3,0.92,1.2,1.12,1.2]
TOP_IN,BOT_IN=0.17,(0.86 if PSUB else 0.72)
H=TOP_IN+sum(HIN)+BOT_IN
fig=plt.figure(figsize=(WIDTH,H))
gs=gridspec.GridSpec(5,4,figure=fig,height_ratios=HIN,hspace=0,wspace=0.55,left=0.09,right=0.95,top=1-TOP_IN/H,bottom=BOT_IN/H)
axa=fig.add_subplot(gs[0,:])
t0,t1=pd.Timestamp("2005-01-01"),G.target.max()
axa.axvspan(pd.Timestamp("2026-05-01"),t1+pd.Timedelta(days=20),color="0.93",lw=0,zorder=0)     #2026/27 forecast period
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
O=G[(G.target>=t0)&(G.target<=t1)].dropna(subset=["obs_pct"]).drop_duplicates("target").sort_values("target")
axa.plot(O.target,O.obs_pct,color="k",lw=1.4,zorder=3,label="Observed (CoralTemp)")
axa.set_xlim(t0,t1+pd.Timedelta(days=20))
axa.set_ylim(0,None)
axa.set_ylabel("Reef cells with DHW ≥ 4 (%)")
axa.legend(frameon=False,loc="upper left")
sm=plt.cm.ScalarMappable(cmap=cmap,norm=matplotlib.colors.BoundaryNorm(np.arange(0.5,8.5),7))
cb=fig.colorbar(sm,ax=axa,fraction=0.02,pad=0.01,ticks=leads,aspect=15)
cb.set_label("Forecast lead month")
axs=np.array([[fig.add_subplot(gs[i,k]) for k in range(4)] for i in (2,4)])

#DHW >= 4 row
ax=axs[0,0]
for k,st in [("El Nino","El Nino"),("non-El Nino","non El Nino"),("All","all")]:
	d=AS.loc[st].sort_index()
	line(ax,d.index,d.anom_corr,scol[k],d.significant.values.astype(bool),lw=1.8 if k=="All" else 1.2,zorder=3 if k=="All" else 2)
xaxis(ax,False)
ax.set_ylabel("Anomaly correlation\n(1985–2026)")
for prod,met in [(L50,"sedi"),(LK,"sedi_k")]:
	static_panel(axs[0,1],DS,met,prod,True,False)
axs[0,1].set_ylabel("SEDI\n(1985–2026)")
for prod,met in [(L50,"hit_rate_P1"),(LK,"hit_rate_P2")]:
	static_panel(axs[0,2],DS,met,prod,False,False)
axs[0,2].set_ylabel("Hit rate\n(1985–2026)")
ax=axs[0,3]
for prod in ["static_k","roll_50","roll_k"]:
	line(ax,RD.index,RD[DHW_ROLL[prod]].values,PROD[prod][0],lw=1.6 if prod=="static_k" else 1.2,zorder=3 if prod=="roll_k" else 2)
for prod,v in DHW_CLIM.items():
	ax.axhline(RD.loc[1,v],color=PROD[prod][0],ls="--",lw=0.7,zorder=0)
ax.set_ylabel("SEDI\n(" + str(P0) + "–" + str(P1) + ")")
for ax in axs[0,1:]:
	xaxis(ax,False)

#Bleaching >= 30% row
ax=axs[1,0]
for k in ["El Nino","non-El Nino"]:     #strata without markers (too few El Nino seasons to calibrate the test)
	d=TT[TT.region==k].set_index("lead").sort_index()
	line(ax,xpos(d.index),d.value.values,scol[k])
d=TT[TT.region=="All"].set_index("lead").sort_index()
line(ax,xpos(d.index),d.value.values,"k",d.significant.astype("boolean").fillna(False).values.astype(bool),lw=1.8,zorder=3)
ax.set_ylabel("Anomaly correlation\n(" + str(TT_Y0) + "–" + str(TT_Y1) + ")")
for prod,met in [(L50,"sedi_P1"),(LK,"sedi_P3")]:
	static_panel(axs[1,1],BB30,met,prod,True,True)
axs[1,1].set_ylabel("SEDI\n(" + str(BY0) + "–" + str(BY1) + ")")
for prod,met in [(L50,"hit_rate_P1"),(LK,"hit_rate_P3")]:
	static_panel(axs[1,2],BB30,met,prod,False,True)
axs[1,2].set_ylabel("Hit rate\n(" + str(BY0) + "–" + str(BY1) + ")")
ax=axs[1,3]
for prod in ["static_k","roll_50","roll_k"]:
	line(ax,xpos(RB.index),RB[BL_ROLL[prod]].values,PROD[prod][0],lw=1.6 if prod=="static_k" else 1.2,zorder=3 if prod=="roll_k" else 2)
for prod,v in BL_CLIM.items():
	ax.axhline(RB.loc[1,v],color=PROD[prod][0],ls="--",lw=0.7,zorder=0)
ax.set_ylabel("SEDI\n(" + str(P0) + "–" + str(P1) + ")")
for ax in axs[1]:
	xaxis(ax,True)

for ax in axs.ravel():
	skill_axis(ax)
lo=min(0,np.floor(np.nanmin(RB[list(BL_ROLL.values())].values)*10)/10)     #rolling 50% bleaching SEDI dips below zero
axs[1,3].set_ylim(lo,1.02)
for ax,l in zip([axa]+list(axs.ravel()),"abcdefghi"):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.02,1.04,l,transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
#Legend: strata (b, f) | products (c-e, g-i) | climatology
hs=[Line2D([],[],color=scol[s_],lw=1.2,marker="o",ms=3) for s_ in scol]
PL=[LK,L50,"roll_k","roll_50"]+(["static_k"] if PSUB else [])
hp=[Line2D([],[],color=PROD[p][0],lw=1.2) for p in PL]
fig.legend(hs+[Line2D([],[],color="0.3",ls="--",lw=0.7)]+hp,[slab[s_] for s_ in scol]+["Climatology (same rule / bias adjustment)"]+[PROD[p][1] for p in PL],
	frameon=False,loc="lower center",bbox_to_anchor=(0.5,0.0),ncol=4,fontsize=6,handlelength=1.6,columnspacing=1.5)
def brace(x0,x1,y,h,label):
	"""Horizontal curly brace in figure coordinates over [x0, x1] (base at y, tip h above it) with its label above the tip."""
	w=(x1-x0)*fig.get_figwidth()                                  #inches
	beta=60.0                                                     #sharpness per inch
	xh=np.linspace(0,w/2,200)
	yh=1/(1+np.exp(-beta*(xh-xh[0])))+1/(1+np.exp(-beta*(xh-xh[-1])))
	yy=np.r_[yh,yh[::-1]]
	yy=(yy-yy.min())/(yy.max()-yy.min())
	xx=x0+np.r_[xh,w-xh[::-1]]/fig.get_figwidth()
	fig.add_artist(Line2D(xx,y+h*yy,color="k",lw=0.6,transform=fig.transFigure))
	fig.text((x0+x1)/2,y+h+0.03/H,label,ha="center",va="bottom",fontsize=6)
#Row titles (one line, user 2026-11-19) and braces over the static (b-d, f-h; user 2026-11-19) and rolling (e, i) panels
BL=(["Leave-5-years-out bias adjustment","Leave-5-years-out DHW, leave-one-year-out bleaching models"] if PSUB else
	["Static bias adjustment","Leave-one-year-out bleaching models"])
for i,(t,lab) in enumerate([("Heat exposure validation (DHW ≥ 4 °C-weeks)",BL[0]),
		("Mass bleaching validation (≥ 30% of coral colonies bleached)",BL[1])]):
	pb,pc,pd_,pe=[axs[i,k].get_position() for k in range(4)]
	yb=pb.y1+0.2/H                                               #brace base, above the panel letters
	hb=0.06/H
	brace(pb.x0,pd_.x1,yb,hb,lab)
	brace(pe.x0,pe.x1,yb,hb,"Rolling past-only")
	fig.text((pb.x0+pe.x1)/2,yb+hb+0.2/H,t,ha="center",va="bottom",fontsize=7)
fn=FIG + ("skill_overview_L5YO+pastonly.png" if PSUB else "skill_overview_LOYO+pastonly.png")
fig.savefig(fn,dpi=300)
print("Saved",fn)
