import sys
import os
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from coracle_utils import FORECAST_PROVINCES,NINO_INITS,provinces_for
from skillplots import rlab
apply_figstyle()

#EXPLORATORY (user 2026-11-04): evolution of the forecast over the 2026/27 El Nino. All initialisations from May 2026 (when
#the El Nino was first forecast) to the latest overlaid on one time axis (May 2026 - April 2027): per initialisation its
#7-month trajectory of the % of forecast locations exposed (19's regional time series, product rule=k (default) or p50),
#forecast solid and counterfactual dashed, coloured by initialisation month. Left: DHW >= 4 (or 8), right: heat-driven
#bleaching >= 10% (or 30%); global on top, coral reef provinces below (layout as 09).
#Usage: python 85_plot_forecast_evolution.py [spec, default v2_mixed] [rule=k|p50] [high]  (high: DHW >= 8 / bleaching >= 30%)
#-> figs/Nino_forecast/<spec>/forecast_evolution_<rule>[_high].png

SPEC=next((a for a in sys.argv[1:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
RULE=next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("rule=")),"k")
HIGH="high" in sys.argv[1:]
TD,TB=(8,30) if HIGH else (4,10)
inits=pd.PeriodIndex(NINO_INITS,freq="M")
T=[]
for i in inits:
	f="data/region_timeseries_pixels_" + str(i) + "_dGMT2025_coraltemp_" + SPEC + ".csv"
	if os.path.exists(f):
		T.append(pd.read_csv(f,parse_dates=["month"]).assign(init=i))
T=pd.concat(T)
T=T[T.rule==RULE]
inits=sorted(T.init.unique())
cmap=plt.get_cmap("plasma")
icol={i:cmap(0.08+0.8*k/max(len(inits)-1,1)) for k,i in enumerate(inits)}
regions=["Global"]+list(FORECAST_PROVINCES)
lab=dict(rlab,Global="Global")

def panel(ax,var,thr,reg):
	d=T[(T.variable==var)&(T.threshold==thr)&(T.region==reg)]
	for i in inits:
		for scen,ls,lw in [("cf","--",0.8),("fact","-",1.3)]:
			x=d[(d.init==i)&(d.scenario==scen)].sort_values("month")
			ax.plot(x.month,x["median"],color=icol[i],ls=ls,lw=lw,alpha=0.95 if scen=="fact" else 0.8)
		#first forecast month (initialisation) marked
		x=d[(d.init==i)&(d.scenario=="fact")&(d.lead_month==1)]
		ax.plot(x.month,x["median"],"o",color=icol[i],ms=2.5,mew=0)
	ax.set_xlim(pd.Timestamp("2026-04-15"),pd.Timestamp("2027-05-20"))     #to the last month of the 2026-11 init
	ax.set_xticks(pd.date_range("2026-05-01","2027-04-01",freq="3MS"))
	ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b\n%Y"))
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.9",lw=0.5)
	n=d.nlocations.iloc[0] if len(d) else 0
	return n

nrow=int(np.ceil((len(regions)-1)/2))
fig=plt.figure(figsize=(WIDTH,2.3+1.55*nrow))
outer=gridspec.GridSpec(1,2,figure=fig,wspace=0.18,left=0.08,right=0.99,top=0.97,bottom=0.1)
letters=iter("abcdefghijklmnopqrstuvwxyz")
axes={}
for h,(var,thr,ylab) in enumerate([("DHW",TD,"Reef area with DHW ≥ " + str(TD) + " (%)"),
		("Bleaching",TB,"Reef area with bleaching ≥ " + str(TB) + "% (%)")]):
	inner=gridspec.GridSpecFromSubplotSpec(1+nrow,2,subplot_spec=outer[h],height_ratios=[1.5]+[1]*nrow,hspace=0.35,wspace=0.12)
	ax=fig.add_subplot(inner[0,:])
	n=panel(ax,var,thr,"Global")
	ax.set_ylim(-3,103)
	ax.set_ylabel(ylab)
	ax.text(0.02,0.95,"Global (n=" + format(int(n),",") + ")",transform=ax.transAxes,va="top")
	axes[(var,"Global")]=ax
	for k,reg in enumerate(regions[1:]):
		if reg not in provinces_for(var,thr):       #no severe-bleaching forecast in the NW Pacific (user 2026-12-06)
			continue
		ax=fig.add_subplot(inner[1+k//2,k%2],sharex=axes[(var,"Global")])
		n=panel(ax,var,thr,reg)
		ax.set_ylim(-3,140)
		ax.set_yticks([0,25,50,75,100])
		ax.text(0.03,0.97,lab[reg] + "\n(n=" + format(int(n),",") + ")",transform=ax.transAxes,va="top")
		if k%2==1:
			ax.tick_params(labelleft=False)
		if k+2<len(regions)-1:
			ax.tick_params(labelbottom=False)
		axes[(var,reg)]=ax
order=[("DHW","Global"),("Bleaching","Global")]+[("DHW",r) for r in regions[1:]]+[("Bleaching",r) for r in regions[1:]]
for key in [k_ for k_ in order if k_ in axes]:
	axes[key].text(-0.02,1.03,next(letters),transform=axes[key].transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h=[Line2D([],[],color=icol[i],lw=1.5,marker="o",ms=2.5,label=i.strftime("%b %Y")) for i in inits]
h+=[Line2D([],[],color="0.3",lw=1.3,label="Forecast"),Line2D([],[],color="0.3",lw=0.8,ls="--",label="Counterfactual forecast")]
fig.legend(handles=h,loc="lower center",ncol=8,frameon=False,bbox_to_anchor=(0.5,0.0),title="Initialisation",title_fontsize=6.5,
	handlelength=1.6,columnspacing=1.0)
fn="figs/Nino_forecast/" + SPEC + "/forecast_evolution_" + RULE + ("_high" if HIGH else "") + ".png"
fig.savefig(fn,dpi=300,bbox_inches="tight")
print("Saved",fn)
