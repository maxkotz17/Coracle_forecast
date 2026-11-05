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

#Development of a past El Nino in the hindcasts and observations (user 2026-11-05), structure as 89: every hindcast
#initialisation of the event (90; May of the onset year to the end of the verification window) as a red 7-month trajectory
#(dot = first month), observed series dashed (colour of the event in 89), % of forecast locations with DHW >= 4 (8) and
#heat-driven bleaching >= 10% (30%), global and coral reef provinces; product rule k (default) or p50.
#Mode "dhw" (user 2026-11-05): DHW only, both events side by side (columns 2015/16 | 2023/24; bleaching is a transform of DHW).
#Usage: python 91_plot_hindcast_events.py <onset year: 2015|2023 | dhw> [spec, default v2_mixed] [rule=k|p50] [high]
#-> figs/hindcast_validation/<spec>/hindcast_event_<year>_<rule>[_high].png, or hindcast_events_dhw_<rule>[_high].png

MODE=sys.argv[1]
SPEC=next((a for a in sys.argv[2:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
RULE=next((a.split("=")[1] for a in sys.argv[2:] if a.startswith("rule=")),"k")
HIGH="high" in sys.argv[2:]
TD,TB=(8,30) if HIGH else (4,10)
COLS=[(2015,"DHW",TD),(2023,"DHW",TD)] if MODE=="dhw" else [(int(MODE),"DHW",TD),(int(MODE),"Bleaching",TB)]
DATA={}
for y in sorted({c[0] for c in COLS}):
	T=pd.read_csv("data/hindcast_event_" + str(y) + "_" + SPEC + ".csv")
	T=T[T.rule==RULE]
	T["month"]=pd.PeriodIndex(T.month,freq="M").to_timestamp()
	DATA[y]=(T[T.kind=="hindcast"],T[T.kind=="observed"])
FCOL="#d62728"
OCOL={1997:"#8c6d31",2009:"#7f7f7f",2015:"#1a9850",2023:"#2a78d6"}
regions=["Global"]+list(FORECAST_PROVINCES)
lab=dict(rlab,Global="Global")

def panel(ax,y,var,thr,reg,step="3MS"):
	H,O=DATA[y]
	d=H[(H.variable==var)&(H.threshold==thr)&(H.region==reg)]
	for i in sorted(H.init.unique()):
		x=d[d.init==i].sort_values("month")
		ax.plot(x.month,x.pct,color=FCOL,lw=0.9,alpha=0.75)
		x=x[x.lead_month==1]
		ax.plot(x.month,x.pct,"o",color=FCOL,ms=2,mew=0)
	o=O[(O.variable==var)&(O.threshold==thr)&(O.region==reg)].sort_values("month")
	ax.plot(o.month,o.pct,color=OCOL[y],lw=1.6,ls=(0,(3,1.5)),zorder=4)
	x0,x1=O.month.min(),O.month.max()
	ax.set_xlim(x0-pd.Timedelta(days=15),x1+pd.Timedelta(days=20))
	ax.set_xticks(pd.date_range(x0,x1-pd.DateOffset(months=2 if step=="6MS" else 0),freq=step))     #small panels: no label at the right edge
	ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b\n%Y"))
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.9",lw=0.5)
	return o.nlocations.iloc[0] if len(o) else 0

ylab={"DHW":"Locations with DHW ≥ " + str(TD) + " (%)","Bleaching":"Locations with bleaching ≥ " + str(TB) + "% (%)"}
nrow=int(np.ceil((len(regions)-1)/2))
fig=plt.figure(figsize=(WIDTH,2.4+1.65*nrow))
outer=gridspec.GridSpec(1,2,figure=fig,wspace=0.18,left=0.08,right=0.99,top=0.97,bottom=0.1)
letters=iter("abcdefghijklmnopqrstuvwxyz")
axes={}
for h,(y,var,thr) in enumerate(COLS):
	inner=gridspec.GridSpecFromSubplotSpec(1+nrow,2,subplot_spec=outer[h],height_ratios=[1.5]+[1]*nrow,hspace=0.45,wspace=0.12)
	ax=fig.add_subplot(inner[0,:])
	n=panel(ax,y,var,thr,"Global")
	ax.set_ylim(-3,103)
	ax.set_ylabel(ylab[var])
	ax.text(0.02,0.95,"Global (n=" + format(int(n),",") + ")",transform=ax.transAxes,va="top")
	if MODE=="dhw":
		ax.set_title(str(y) + "/" + str(y+1)[2:] + " El Niño",fontsize=7,fontweight="bold")
	axes[(h,"Global")]=ax
	for k,reg in enumerate(regions[1:]):
		ax=fig.add_subplot(inner[1+k//2,k%2])
		n=panel(ax,y,var,thr,reg,"6MS")
		ax.set_ylim(-3,140)
		ax.set_yticks([0,25,50,75,100])
		ax.text(0.03,0.97,lab[reg] + "\n(n=" + format(int(n),",") + ")",transform=ax.transAxes,va="top")
		if k%2==1:
			ax.tick_params(labelleft=False)
		if k+2<len(regions)-1:
			ax.tick_params(labelbottom=False)
		axes[(h,reg)]=ax
order=[(0,"Global"),(1,"Global")]+[(0,r) for r in regions[1:]]+[(1,r) for r in regions[1:]]
for key in order:
	axes[key].text(-0.02,1.03,next(letters),transform=axes[key].transAxes,fontweight="bold",fontsize=LETTER,ha="right")
if MODE=="dhw":
	h=[Line2D([],[],color=FCOL,lw=1.0,marker="o",ms=2.5,label="Hindcasts (monthly initialisations; dot = first month)")]
	h+=[Line2D([],[],color=OCOL[y],lw=1.6,ls=(0,(3,1.5)),label="Observed " + str(y) + "/" + str(y+1)[2:]) for y in DATA]
	fn="figs/hindcast_validation/" + SPEC + "/hindcast_events_dhw_" + RULE + ("_high" if HIGH else "") + ".png"
else:
	y=COLS[0][0]
	inits=sorted(DATA[y][0].init.unique())
	h=[Line2D([],[],color=FCOL,lw=1.0,marker="o",ms=2.5,label="Hindcasts (initialisations " + pd.Period(inits[0]).strftime("%b %Y") + "–"
		+ pd.Period(inits[-1]).strftime("%b %Y") + ")"),
		Line2D([],[],color=OCOL[y],lw=1.6,ls=(0,(3,1.5)),label="Observed " + str(y) + "/" + str(y+1)[2:])]
	fn="figs/hindcast_validation/" + SPEC + "/hindcast_event_" + str(y) + "_" + RULE + ("_high" if HIGH else "") + ".png"
fig.legend(handles=h,loc="lower center",ncol=len(h),frameon=False,bbox_to_anchor=(0.5,0.0),handlelength=2.4,columnspacing=1.5)
fig.savefig(fn,dpi=300,bbox_inches="tight")
print("Saved",fn)
