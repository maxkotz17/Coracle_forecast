import sys
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.patches
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from coracle_utils import FORECAST_PROVINCES,NINO_INITS,provinces_for
from skillplots import rlab
apply_figstyle()

#Main figure of the 2026/27 El Nino forecast (user 2026-11-10; validation is shown elsewhere): one panel per region (global +
#the 5 forecast coral reef provinces, 3 columns x 2 rows of equal panels), % of forecast locations with heat-driven bleaching
#>= 10% (30% with "high"; mode dhw: DHW >= 4 / 8). Solid red: every forecast initialisation since May 2026 (19's regional time
#series, factual; dot = initialisation month). Dashed: observed 2015/16 (green) and 2023/24 (blue), shifted onto the 2026/27
#calendar (same months since May of the onset year; 90's observed series, May of the onset year to the end of the
#verification window), and 2026 so far (black; 89's file). Same rule for all series (observed: lead-0 k of 41 / 79).
#"uncertainty" (user 2026-11-11): red band (alpha 0.1) for the latest initialisation only = 5-95% range over the realisations
#(bleaching: 1000 member x slope x impact-parameter draws; DHW: members) of the % of locations reaching the threshold (19's rule
#"realisations"). That series is biased low for bleaching (realisation-wise frequency bias 0.45-0.8), so by default the range is
#re-centred on the rule's value (rule + p05 - median ... rule + p95 - median, clipped to 0-100); "uncertainty=raw" draws p05-p95 as is.
#"uncertainty=rules" (user 2026-11-11): band between the rule's value and the conservative 50% rule (p50) instead (DHW with rule=k:
#k vs p50 as well).
#"paper" (user 2026-11-13, Figure 2 of the main text, styled after figs/bleaching_forecast_redesign.pdf): panels Global, GBR, Coral
#Triangle, Western Indian Ocean, Tropical Atlantic, NW Pacific (since 2026-11-13: Global, Tropical Atlantic, NW Pacific | Western Indian
#Ocean, Coral Triangle, GBR, as Figure 1; black x / y axes, dashed grey gridlines); all inits solid red (no dots), the 50% rule of the latest init as a
#dashed red lower bound (no shading), grey background = window of the latest init, observed series solid (2026/27 black, 2023/24
#slate, 2015/16 light slate), month-only x ticks, no panel letters / n / notes, legend centred below.
#2026-12-06 (user): panel letters a, b, ... in the paper variants; Figure 2 = "bleaching high paper" (severe, >= 30%: Global + the four provinces with a severe-bleaching forecast,
#legend in the sixth slot), SI / Extended Data version = "bleaching paper" (>= 10%: Global + five provinces incl. NW Pacific); rule k = k tuned at the threshold shown.
#Global = % of the reef area of all five forecast provinces at both thresholds.
#2026-12-08 (user), paper variants: only the latest initialisation (tuned k solid, 50% rule dashed) and 2026 observed up to the month before it; one observed line per event, all with
#the tuned k (lead-0 k); y axis "at risk of severe bleaching". 2026-12-10 (user): 2026 observed also under the 50% rule (black dashed, in the legend).
#Usage: python 97_plot_nino_forecast_main.py [bleaching|dhw] [spec, default v2_mixed] [rule=k|p50, default k] [high] [uncertainty[=raw]] [paper]
#-> figs/Nino_forecast/<spec>/nino_forecast_<bleaching|dhw>_<rule>[_high][_unc|_uncraw|_paper].png

MODE=next((a for a in sys.argv[1:] if a in ("dhw","bleaching")),"bleaching")
SPEC=next((a for a in sys.argv[1:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
RULE=next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("rule=")),"k")
HIGH="high" in sys.argv[1:]
TD,TB=(8,30) if HIGH else (4,10)
VAR,THR=("DHW",TD) if MODE=="dhw" else ("Bleaching",TB)
UNC=next((a.split("=")[1] if "=" in a else "centred" for a in sys.argv[1:] if a.startswith("uncertainty")),None)

#Forecasts of the 2026/27 El Nino
import os
INITS=[i for i in NINO_INITS if os.path.exists("data/region_timeseries_pixels_" + i + "_dGMT2025_coraltemp_" + SPEC + ".csv")]
F=pd.concat([pd.read_csv("data/region_timeseries_pixels_" + i + "_dGMT2025_coraltemp_" + SPEC + ".csv").assign(init=i) for i in INITS])
F=F[(F.scenario=="fact")&(F.variable==VAR)&(F.threshold==THR)].rename(columns={"median":"pct"})
F["month"]=pd.to_datetime(F.month)
R=F[(F.rule=="realisations")&(F.init==INITS[-1])].set_index(["region","month"])
R50=F[(F.rule=="p50")&(F.init==INITS[-1])].set_index(["region","month"])
F=F[F.rule==RULE]
if UNC:
	U=F[F.init==INITS[-1]].set_index(["region","month"])[["pct"]].join(R[["pct","p05","p95"]],rsuffix="_r")
	if UNC=="raw":
		U["lo"],U["hi"]=U.p05,U.p95
	elif UNC=="rules":
		U=U.join(R50[["pct"]],rsuffix="_50")
		U["lo"]=U[["pct","pct_50"]].min(axis=1)
		U["hi"]=U[["pct","pct_50"]].max(axis=1)
	else:
		U["lo"]=(U.pct+U.p05-U.pct_r).clip(0,100)
		U["hi"]=(U.pct+U.p95-U.pct_r).clip(0,100)
	U=U.reset_index()
#Observed: past events shifted to 2026/27, and 2026 so far
OBS={}
for y in (2015,2023):
	T=pd.read_csv("data/hindcast_event_" + str(y) + "_" + SPEC + ".csv")
	T=T[(T.kind=="observed")&(T.rule==RULE)&(T.variable==VAR)&(T.threshold==THR)].copy()
	T["month"]=pd.PeriodIndex(T.month,freq="M").to_timestamp()+pd.DateOffset(years=2026-y)
	OBS[y]=T
O=pd.read_csv("data/obs_nino_region_timeseries_" + SPEC + "_" + (RULE if VAR=="Bleaching" else "k") + ("_high" if HIGH else "") + ".csv",parse_dates=["month"])
OBS[2026]=O[(O.start==2026)&(O.variable==VAR)&(O.threshold==THR)]

PAPER="paper" in sys.argv[1:]
FCOL="#d62728"
OCOL={2015:"#1a9850",2023:"#2a78d6",2026:"black"}
OLAB={2015:"Observed 2015/16",2023:"Observed 2023/24",2026:"Observed 2026/27"}
X0=pd.Timestamp("2026-05-01")
X1=max(o.month.max() for o in OBS.values())     #end of the longest observed window (2015/16: November of the second year)
regions=["Global"]+list(provinces_for(VAR,THR))
lab=dict(rlab,Global="Global")
ylab={"DHW":"Reef area with DHW ≥ " + str(TD) + " (%)","Bleaching":"Reef area with heat-driven bleaching ≥ " + str(TB) + "% (%)"}

if PAPER:
	FCOL="#d62828"
	OCOL={2015:"#a3b8cc",2023:"#4f6d8a",2026:"#1a1a1a"}
	regions=[r for r in ["Global","Caribbean","NW_Pacific","Western_Indian_Ocean","Coral_Triangle","GBR"] if r=="Global" or r in provinces_for(VAR,THR)]
	L=F[(F.init==INITS[-1])].month
	W0,W1=L.min(),L.max()
	ylab={"DHW":"Share of reef area experiencing DHW ≥ " + str(TD) + " °C-weeks (%)",
		"Bleaching":"Share of reef area at risk of " + ("severe bleaching (%)" if HIGH else "bleaching ≥ " + str(TB) + "% (%)")}
	OBS[2026]=OBS[2026][OBS[2026].month<W0]
	#observed 2026 under the 50% rule, black dashed (user 2026-12-10), joined to the first month of the 50%-rule forecast
	O50=pd.read_csv("data/obs_nino_region_timeseries_" + SPEC + "_p50" + ("_high" if HIGH else "") + ".csv",parse_dates=["month"])
	O50=O50[(O50.start==2026)&(O50.variable==VAR)&(O50.threshold==THR)&(O50.month<W0)]
	fig,axs=plt.subplots(2,3,figsize=(WIDTH,4.3),sharex=True,sharey=True,gridspec_kw=dict(hspace=0.32,wspace=0.1,left=0.075,right=0.99,top=0.95,bottom=0.12))
	for ax,reg in zip(axs.flat,regions):
		ax.axvspan(W0-pd.Timedelta(days=15),W1+pd.Timedelta(days=15),color="#f0f0f0",lw=0,zorder=0)
		for y in (2015,2023,2026):
			o=OBS[y][OBS[y].region==reg].sort_values("month")
			ax.plot(o.month,o.pct,color=OCOL[y],lw=1.5 if y==2026 else 1.1,solid_capstyle="round",zorder=5 if y==2026 else 2)
		d=F[F.region==reg]
		x=d[d.init==INITS[-1]].sort_values("month")
		ax.plot(x.month,x.pct,color=FCOL,lw=1.5,solid_capstyle="round",zorder=4)
		#last observed month -> first forecast month (tuned k) in the observed colour, as the press figures (user 2026-12-08)
		o=OBS[2026][OBS[2026].region==reg].sort_values("month")
		ax.plot([o.month.iloc[-1],x.month.iloc[0]],[o.pct.iloc[-1],x.pct.iloc[0]],color=OCOL[2026],lw=1.5,solid_capstyle="round",zorder=5)
		x=R50.loc[reg].sort_index()
		ax.plot(x.index,x.pct,color=FCOL,lw=1.3,ls=(0,(3,1.5)),zorder=3)
		o=O50[O50.region==reg].sort_values("month")
		ax.plot(list(o.month)+[x.index[0]],list(o.pct)+[x.pct.iloc[0]],color=OCOL[2026],lw=1.3,ls=(0,(3,1.5)),zorder=4.5)
		ax.set_title("     " + lab[reg],loc="left",fontsize=8,fontweight="bold",pad=4)
		ax.text(0,1.0,"abcdef"[regions.index(reg)],transform=ax.transAxes+matplotlib.transforms.ScaledTranslation(0,4/72,fig.dpi_scale_trans),fontweight="bold",
			fontsize=LETTER,ha="left",va="baseline")
		ax.set_xlim(X0-pd.Timedelta(days=12),X1+pd.Timedelta(days=12))
		ax.set_xticks(pd.date_range(X0,X1,freq="3MS"))
		ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b"))
		ax.set_ylim(-2,104)
		ax.set_yticks([0,25,50,75,100])
		ax.tick_params(length=2.5,width=0.6,color="black")
		ax.spines[["top","right"]].set_visible(False)
		ax.spines[["left","bottom"]].set_color("black")
		ax.spines[["left","bottom"]].set_linewidth(0.6)
		ax.grid(axis="y",color="0.75",lw=0.5,ls=(0,(3,3)),zorder=1)
	fig.supylabel(ylab[VAR],fontsize=7,x=0.012)
	TR=" (tuned risk)" if RULE=="k" else " (50% risk)"
	h=[Line2D([],[],color=FCOL,lw=1.5,label="Forecast" + TR),Line2D([],[],color=FCOL,lw=1.3,ls=(0,(3,1.5)),label="Forecast (50% risk)")]
	h+=[Line2D([],[],color=OCOL[2026],lw=1.5,label=OLAB[2026] + TR),Line2D([],[],color=OCOL[2026],lw=1.3,ls=(0,(3,1.5)),label=OLAB[2026] + " (50% risk)")]
	h+=[Line2D([],[],color=OCOL[y],lw=1.1,label=OLAB[y] + TR) for y in (2023,2015)]
	if len(regions)<axs.size:                #severe bleaching: legend in the free slot, month labels on the panel above it
		last=axs.flat[len(regions)]
		last.axis("off")
		axs[0,-1].tick_params(labelbottom=True)
		last.legend(handles=h,loc="center left",frameon=False,handlelength=2.2,labelspacing=0.9)
	else:
		fig.legend(handles=h,loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(0.53,-0.025),handlelength=2.2,columnspacing=1.6)
	fn="figs/Nino_forecast/" + SPEC + "/nino_forecast_" + MODE + "_" + RULE + ("_high" if HIGH else "") + "_paper.png"
	fig.savefig(fn,dpi=300,bbox_inches="tight")
	fig.savefig(fn.replace(".png",".pdf"),bbox_inches="tight")
	print("Saved",fn)
	sys.exit()

fig,axs=plt.subplots(2,3,figsize=(WIDTH,4.2),sharex=True,sharey=True,gridspec_kw=dict(hspace=0.3,wspace=0.08,left=0.075,right=0.99,top=0.97,bottom=0.17))
for k,(ax,reg) in enumerate(zip(axs.flat,regions)):
	d=F[F.region==reg]
	for i in INITS:
		x=d[d.init==i].sort_values("month")
		ax.plot(x.month,x.pct,color=FCOL,lw=1.0,alpha=0.8,zorder=3)
		ax.plot(x.month.iloc[:1],x.pct.iloc[:1],"o",color=FCOL,ms=2.5,mew=0,zorder=3)
	if UNC:
		u=U[U.region==reg].sort_values("month")
		ax.fill_between(u.month,u.lo,u.hi,color=FCOL,alpha=0.1,lw=0,zorder=1)
	for y,o in OBS.items():
		o=o[o.region==reg].sort_values("month")
		ax.plot(o.month,o.pct,color=OCOL[y],lw=1.5 if y==2026 else 1.2,ls=(0,(3,1.5)),zorder=4 if y==2026 else 2)
	n=OBS[2026][OBS[2026].region==reg].nlocations
	ax.set_title(lab[reg] + (" (n=" + format(int(n.iloc[0]),",") + ")" if len(n) else ""),loc="left",fontsize=7,pad=3)
	ax.text(-0.03,1.035,"abcdef"[k],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right",va="bottom")
	ax.set_xlim(X0-pd.Timedelta(days=15),X1+pd.Timedelta(days=20))
	ax.set_xticks(pd.date_range(X0,X1,freq="3MS"))
	ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b\n'%y"))
	ax.set_ylim(-3,103)
	ax.set_yticks([0,25,50,75,100])
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.9",lw=0.5)
fig.supylabel(ylab[VAR],fontsize=7,x=0.01)
h=[Line2D([],[],color=FCOL,lw=1.0,marker="o",ms=2.5,label="Forecasts (initialisations " + pd.Period(INITS[0]).strftime("%b") + "–"
	+ pd.Period(INITS[-1]).strftime("%b %Y") + "; dot = initialisation month)")]
if UNC:
	h+=[matplotlib.patches.Patch(color=FCOL,alpha=0.1,lw=0,label=("Range to the 50% rule (" if UNC=="rules" else "5–95% range (")
		+ pd.Period(INITS[-1]).strftime("%b %Y") + ")")]
h+=[Line2D([],[],color=OCOL[y],lw=1.5 if y==2026 else 1.2,ls=(0,(3,1.5)),label=OLAB[y]) for y in (2026,2015,2023)]
fig.legend(handles=h,loc="lower center",ncol=3 if UNC else 4,frameon=False,bbox_to_anchor=(0.53,0.0),handlelength=2.4,columnspacing=1.5)
fn="figs/Nino_forecast/" + SPEC + "/nino_forecast_" + MODE + "_" + RULE + ("_high" if HIGH else "") + ({"centred":"_unc","raw":"_uncraw","rules":"_uncrules"}[UNC] if UNC else "") + ".png"
fig.savefig(fn,dpi=300,bbox_inches="tight")
print("Saved",fn)
