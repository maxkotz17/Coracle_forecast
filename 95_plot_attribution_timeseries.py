import sys
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from coracle_utils import FORECAST_PROVINCES
from skillplots import rlab
apply_figstyle()

#SI attribution time series of the 2026/27 El Nino (user 2026-11-05): structure of the 2026/27 column of 91's
#hindcast_events_<dhw|bleaching>_<rule>[_high].png (global on top, coral reef provinces in two columns below), every
#initialisation May-Oct 2026 as a 7-month trajectory (dot = initialisation month), forecast red and counterfactual (current
#warming removed) blue, from 19's regional time series (scenario fact / cf of the same rule), observed months so far black
#dashed (89's data/obs_nino_region_timeseries_<spec>_<rule>[_high].csv; DHW uses the k file, observed DHW does not depend on
#the rule). Axis: May 2026 to the last forecast month.
#Usage: python 95_plot_attribution_timeseries.py [dhw|bleaching, default bleaching] [spec, default v2_mixed] [rule=k|p50|kn, default kn] [high]
#-> figs/Nino_forecast/<spec>/attribution_timeseries_<dhw|bleaching>_<rule>[_high].png

ARGS=sys.argv[1:]
MODE="dhw" if "dhw" in ARGS else "bleaching"
SPEC=next((a for a in ARGS if a in ("v2_mixed","v2_linear")),"v2_mixed")
RULE=next((a.split("=")[1] for a in ARGS if a.startswith("rule=")),"kn")
HIGH="high" in ARGS
TD,TB=(8,30) if HIGH else (4,10)
VAR,THR=("DHW",TD) if MODE=="dhw" else ("Bleaching",TB)

INITS=[str(p) for p in pd.period_range("2026-05","2026-10",freq="M")]
F=pd.concat([pd.read_csv("data/region_timeseries_pixels_" + i + "_dGMT2025_coraltemp_" + SPEC + ".csv").assign(init=i) for i in INITS])
F=F[(F.rule==RULE)&(F.variable==VAR)&(F.threshold==THR)].rename(columns={"median":"pct"})
F["month"]=pd.to_datetime(F.month)
Ob=pd.read_csv("data/obs_nino_region_timeseries_" + SPEC + "_" + (RULE if VAR=="Bleaching" else "k") + ("_high" if HIGH else "") + ".csv",parse_dates=["month"])
Ob=Ob[(Ob.start==2026)&(Ob.variable==VAR)&(Ob.threshold==THR)]
X0,X1=pd.Timestamp("2026-05-01"),F.month.max()
SCOL={"fact":"#d62728","cf":"#2166ac"}
regions=["Global"]+list(FORECAST_PROVINCES)
lab=dict(rlab,Global="Global")

def panel(ax,reg,step,fmt):
	d=F[F.region==reg]
	for sc in ("cf","fact"):     #forecast drawn on top
		for i in INITS:
			x=d[(d.init==i)&(d.scenario==sc)].sort_values("month")
			ax.plot(x.month,x.pct,color=SCOL[sc],lw=0.9,alpha=0.75)
			x=x[x.lead_month==1]
			ax.plot(x.month,x.pct,"o",color=SCOL[sc],ms=2,mew=0)
	o=Ob[Ob.region==reg].sort_values("month")
	ax.plot(o.month,o.pct,color="black",lw=1.4,ls=(0,(3,1.5)),zorder=4)
	ax.set_xlim(X0-pd.Timedelta(days=15),X1+pd.Timedelta(days=20))
	ax.set_xticks(pd.date_range(X0,X1,freq=step))
	ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter(fmt))
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.9",lw=0.5)
	return d.nlocations.iloc[0] if len(d) else 0

ylab={"DHW":"Locations with DHW ≥ " + str(TD) + " (%)","Bleaching":"Locations with bleaching ≥ " + str(TB) + "% (%)"}
nrow=int(np.ceil((len(regions)-1)/2))
fig=plt.figure(figsize=(WIDTH,1.9+1.25*nrow))
inner=gridspec.GridSpec(1+nrow,2,figure=fig,height_ratios=[1.5]+[1]*nrow,hspace=0.45,wspace=0.08,left=0.08,right=0.99,top=0.97,bottom=0.1)
letters=iter("abcdefghijklmnopqrstuvwxyz")
ax=fig.add_subplot(inner[0,:])
n=panel(ax,"Global","MS","%b\n%Y")
ax.set_ylim(-3,103)
ax.text(0.01,0.95,"Global (n=" + format(int(n),",") + ")",transform=ax.transAxes,va="top")
ax.text(-0.01,1.03,next(letters),transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
for k,reg in enumerate(regions[1:]):
	ax=fig.add_subplot(inner[1+k//2,k%2])
	n=panel(ax,reg,"2MS","%b\n%Y")
	ax.set_ylim(-3,140)
	ax.set_yticks([0,25,50,75,100])
	ax.text(0.02,0.97,lab[reg] + " (n=" + format(int(n),",") + ")",transform=ax.transAxes,va="top")
	if k%2==1:
		ax.tick_params(labelleft=False)
	if k+2<len(regions)-1:
		ax.tick_params(labelbottom=False)
	ax.text(-0.02,1.03,next(letters),transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.supylabel(ylab[VAR],x=0.02,fontsize=7)     #one label for all panels
h=[Line2D([],[],color=SCOL["fact"],lw=1.0,marker="o",ms=2.5,label="Forecast (dot = initialisation month)"),
	Line2D([],[],color=SCOL["cf"],lw=1.0,marker="o",ms=2.5,label="Counterfactual without current warming"),
	Line2D([],[],color="black",lw=1.4,ls=(0,(3,1.5)),label="Observed")]
fig.legend(handles=h,loc="lower center",ncol=len(h),frameon=False,bbox_to_anchor=(0.5,0.0),handlelength=2.4,columnspacing=1.5)
fn="figs/Nino_forecast/" + SPEC + "/attribution_timeseries_" + MODE + "_" + RULE + ("_high" if HIGH else "") + ".png"
fig.savefig(fn,dpi=300,bbox_inches="tight")
print("Saved",fn)
