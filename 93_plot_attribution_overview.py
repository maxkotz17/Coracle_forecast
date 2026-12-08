import sys
from coracle_utils import LATEST_INIT,SEVERE_PROVINCES
import importlib
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
import cartopy.crs as ccrs
import cartopy.feature as cfeature
apply_figstyle()

#Overview of the attribution component of the bleaching forecast (user 2026-11-05), one figure:
# a (top, full width) map of the fraction of attributable forecast risk (FAFR = 1 - P_cf / P_f) of heat-driven bleaching >= 30%
#   per location (19 FAFR_Bleaching30; P over the 1000 realisations in the stats window, lead months 2-7; computed where
#   P_f >= 0.1, grey where P_f < 0.1), 0.25 deg medians, Reds as the FAFR map of 12
# b % of reef locations whose peak heat-driven bleaching exceeds each level, forecast vs counterfactual forecast (20; 21's
#   exceedance_panel: median, 95% range, counterfactual 99th percentile)
# c of the locations with a forecast risk of at least 10% (P_f >= 0.1 over the realisations, the locations where FAFR is defined and
#   coloured in a; user 2026-11-05: a fixed share independent of the k / p50 products), the % with FAFR at or above each threshold, bleaching
#   >= 10% and >= 30% (21's fafr_panel; values at FAFR 0.5 and 0.8, dashed)
#"ts" (trial, user 2026-11-13): an extra top row of three panels, % of locations with heat-driven bleaching >= 30% (tuned k,
#as Figure 2 = 97 paper) in the Western Indian Ocean, Coral Triangle and Great Barrier Reef, forecast (red) vs counterfactual
#forecast (black) of the latest initialisation (19's regional time series): solid = tuned k at 30% (upper bound), dashed = 50% rule
#(lower bound), no shading (user 2026-11-18, replacing the 5-95% over realisations: the rolling past-only validation 106 shows
#the k rule over-calls by ~20-50% at short leads and the 50% rule under-calls increasingly with lead); the other
#panels shift to d-f.
#"ts" since 2026-12-08 (user; Figure 4): the exceedance curves are dropped; below a-c the map (d) under the first two panels and the FAFR curves (e) under the third; y axis "at risk of
#severe bleaching", legend with all four lines (tuned risk = tuned k, 50% risk = 50% rule).
#Map centred on 160E with dark grey dots at the reefs of the provinces without a forecast (mapstyle.py, user 2026-11-13).
#Usage: python 93_plot_attribution_overview.py [tag, default <coracle_utils.LATEST_INIT>_dGMT2025_coraltemp] [spec, default v2_mixed] [ts]
#-> figs/Nino_forecast/<spec>/attribution_overview_<tag>[_ts].png

tag=next((a for a in sys.argv[1:] if a.startswith("20")),LATEST_INIT + "_dGMT2025_coraltemp")
SPEC=next((a for a in sys.argv[1:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
TS="ts" in sys.argv[1:]
sys.argv=[sys.argv[0],SPEC,"rule=k"]     #read by 21 at import (bleaching thresholds 10 / 30); its exposure columns are replaced below
P21=importlib.import_module("21_plot_exceedance_FAFR")
M=pd.read_csv("data/pixel_metrics_" + tag + "_" + SPEC + ".csv")
E=pd.read_csv("data/exceedance_curves_pixels_" + tag + "_leads2-7_" + SPEC + ".csv")

#### a: map ####
res=0.25
G=M[M.valid_Bleaching30].copy()
G["lat"]=np.floor(G.lat/res)*res+res/2
G["lon"]=np.floor(G.lon/res)*res+res/2
G["low"]=G.P_Bleaching30_fact<0.1
B=G.groupby(["lat","lon"]).agg(fafr=("FAFR_Bleaching30","median"),low=("low","mean")).reset_index()
B["low"]=B.low>0.5
from mapstyle import proj,data_crs,base_map,nonforecast_dots,NOFC_COLOR
if TS:
	fig=plt.figure(figsize=(WIDTH,4.3))
	gst=gridspec.GridSpec(1,3,figure=fig,wspace=0.12,left=0.08,right=0.985,top=0.955,bottom=0.625)
	gsb=gridspec.GridSpec(1,3,figure=fig,wspace=0.12,left=0.08,right=0.985,top=0.43,bottom=0.1)
	letters="d e"
	from skillplots import rlab
	T=pd.read_csv("data/region_timeseries_pixels_" + tag + "_" + SPEC + ".csv",parse_dates=["month"])
	T=T[(T.variable=="Bleaching")&(T.threshold==30)]
	for k,reg in enumerate(["Western_Indian_Ocean","Coral_Triangle","GBR"]):
		axt=fig.add_subplot(gst[k])
		for sc,col,al in [("cf","black",0.2),("fact","#d62828",0.18)]:
			d=T[(T.region==reg)&(T.scenario==sc)]
			x,p50=[d[d.rule==ru].sort_values("month").set_index("month")["median"] for ru in ("k","p50")]
			p50=p50.reindex(x.index)
			#Two curves, no shading (user 2026-11-18): 50% rule = lower bound, tuned k = upper bound
			x=x.reset_index()
			p50=p50.reset_index()
			axt.plot(p50.month,p50["median"],color=col,lw=1.1,ls=(0,(3,1.5)))
			axt.plot(x.month,x["median"],color=col,lw=1.4,solid_capstyle="round")
		axt.set_title(rlab[reg],loc="left",fontsize=7,pad=3)
		axt.set_ylim(-2,104)
		axt.set_yticks([0,25,50,75,100])
		if k:
			axt.set_yticklabels([])
		else:
			axt.set_ylabel("Share of reef area at risk\nof severe bleaching (%)")
		axt.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b"))
		axt.set_xticks(x.month)
		axt.grid(axis="y",color="0.92",lw=0.5)
		axt.spines[["top","right"]].set_visible(False)
		axt.text(-0.02,1.04,"abc"[k],transform=axt.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
	DASH=(0,(3,1.5))
	fig.legend(handles=[Line2D([],[],color=c,lw=w,ls=ls,label=l + r) for c,l in [("#d62828","Forecast"),("black","Counterfactual forecast")]
		for w,ls,r in [(1.4,"-"," (tuned risk)"),(1.1,DASH," (50% risk)")]],ncol=2,frameon=False,loc="center",bbox_to_anchor=(0.53,0.53),handlelength=2.4,columnspacing=2.5)
else:
	fig=plt.figure(figsize=(WIDTH,5.2))
	gs=gridspec.GridSpec(2,2,figure=fig,height_ratios=[1.3,1],hspace=0.3,wspace=0.25,left=0.08,right=0.98,top=0.985,bottom=0.1)
	letters="abc"
if TS:
	ax=fig.add_axes([0.04,0.155,0.575,0.275],projection=proj,anchor="NW")        #top aligned with e, ends left of its y label
else:
	ax=fig.add_subplot(gs[0,:],projection=proj)
base_map(ax)
nonforecast_dots(ax,s=0.6,provinces=SEVERE_PROVINCES)     #severe bleaching: no NW Pacific (user 2026-12-06)
p_bounds=[0,0.2,0.4,0.6,0.8,1.0]
cmap=mcolors.ListedColormap(plt.get_cmap("Reds")(np.linspace(0.15,1,len(p_bounds)-1)))
norm=mcolors.BoundaryNorm(p_bounds,cmap.N)
L=B[B.low|~np.isfinite(B.fafr)]
ax.scatter(L.lon,L.lat,c=[(0.75,0.75,0.75,1)],s=0.6,lw=0,transform=data_crs,zorder=2)
H=B[~B.low&np.isfinite(B.fafr)].sort_values("fafr")
ax.scatter(H.lon,H.lat,c=cmap(norm(H.fafr.clip(0,1).values)),s=0.6,lw=0,transform=data_crs,zorder=3)
if TS:
	cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=norm),cax=fig.add_axes([0.06,0.118,0.3,0.018]),orientation="horizontal")
else:
	cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=norm),ax=ax,orientation="horizontal",fraction=0.06,pad=0.03,aspect=40,shrink=0.5)
cb.set_label("Fraction of attributable forecast risk," + ("\n" if TS else " ") + "heat-driven bleaching ≥ 30%")
cb.set_ticks(p_bounds)
ax.legend(handles=[Line2D([],[],marker="o",ls="",color=(0.75,0.75,0.75,1),ms=3,label="P(bleaching ≥ 30%) < 0.1"),
	Line2D([],[],marker="o",ls="",color=NOFC_COLOR,ms=3,label="Reefs without a forecast")],frameon=False,
	borderaxespad=0,handletextpad=0.2,**(dict(loc="upper left",bbox_to_anchor=(0.4,0.14),bbox_transform=fig.transFigure,fontsize=6.5) if TS
	else dict(loc="lower left",bbox_to_anchor=(0.62,0.02),fontsize=5.5)))
ax.text(0.0,1.04 if TS else 1.03,letters[0],transform=ax.transAxes,fontweight="bold",fontsize=LETTER)

#### b, c: curves (21's panels) ####
if not TS:
	axb=fig.add_subplot(gs[1,0])
	P21.exceedance_panel(axb,E,"Global","Bleaching",lw=1.5)
	axb.set_xlabel("Peak heat-driven bleaching (% of colonies)")
	axb.set_ylabel("Reef area exceeding level (%)")
	axb.legend(*[x[::-1] for x in axb.get_legend_handles_labels()],frameon=False,loc="upper right")
axc=fig.add_subplot(gsb[0,2] if TS else gs[1,1])
#Locations at risk: P_f >= 0.1 (passed to fafr_panel as its exposure column)
Mr=M.copy()
for t in (10,30):
	Mr["exposed_Bleaching" + str(t) + "_fact"]=Mr["P_Bleaching" + str(t) + "_fact"]>=0.1
P21.fafr_panel(axc,Mr,"Global","Bleaching",[10,30],lw=1.5,fontsize=6.5,marks=(0.5,0.8))     #0.8: "vast majority" (user 2026-11-05)
axc.set_xlabel("Fraction of attributable\nforecast risk threshold" if TS else "Fraction of attributable forecast risk threshold")
axc.set_ylabel("Reef area at risk\nexceeding level (%)" if TS else "Reef area at risk exceeding level (%)",labelpad=1 if TS else None)
axc.legend(frameon=False,loc="lower left")
for a_,l_ in ([] if TS else [(axb,letters[1])])+[(axc,letters[2])]:
	a_.set_ylim(0,100)
	a_.grid(axis="y",color="0.92",lw=0.5)
	a_.spines[["top","right"]].set_visible(False)
	a_.text(-0.02,1.04,l_,transform=a_.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fn="figs/Nino_forecast/" + SPEC + "/attribution_overview_" + tag + ("_ts" if TS else "") + ".png"
fig.savefig(fn,dpi=300)
print("Saved",fn)
