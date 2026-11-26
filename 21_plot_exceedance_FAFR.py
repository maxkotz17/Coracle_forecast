import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figstyle()
import sys
import os

#Per region (and globally), for all forecast locations over the stats window:
# a, b: % of locations whose peak DHW / heat-driven bleaching exceeds each level, forecast vs
#       counterfactual forecast (as Coracle Extended Data Fig. 6: median, 95% range, and the
#       counterfactual's 99th percentile)
# c, d: of the locations forecast to be exposed (threshold reached in >=50% of members/realisations),
#       the % with a fraction of attributable forecast risk (FAFR) at or above each threshold, for
#       DHW >= 4/8 and bleaching >= 10/20% (conditioning on exposure separates how attributable the
#       risk is from how many locations are at risk, shown in a, b)
#Run locally on 20_exceedance_curves.py and 19_pixels_aggregate.py output.
#Usage: python 21_plot_exceedance_FAFR.py <tag_leads, e.g. 2026-10_dGMT2025_coraltemp_leads2-7> [spec]
#spec (v2_mixed / v2_linear): 20/19 outputs with suffix _<spec> -> figs/Nino_forecast/<spec>/
#The panel functions are also used by 35_plot_exceedance_FAFR_regions.py.

far_thresholds=np.round(np.arange(0,1.0001,0.01),2)
#Regions = coral reef provinces (70) and bleaching thresholds 10% / 30% for the v2 specs (19 <tag> <spec>; no-model regions: DHW
#panels only); the coracle_v1 products keep 10% / 20%
_V2=any(a in ("v2_mixed","v2_linear") for a in sys.argv[1:])
#Forecast product for the exposure that conditions the FAFR panels (19; user 2026-10-30): rule=k (bleaching exposure with
#the tuned k) or rule=p50 (>= 50% of realisations); v2 specs without rule= make both (file suffix _k / _p50)
RULE=next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("rule=")),None)
RSX="" if RULE is None else "_" + RULE
def run_both_rules():
	"""v2 specs without rule=: rerun the calling script once per product."""
	if _V2 and RULE is None:
		import subprocess
		for r in ["k","p50"]:
			subprocess.run([sys.executable,sys.argv[0]]+sys.argv[1:]+["rule=" + r],check=True)
		sys.exit(0)
from coracle_utils import FORECAST_PROVINCES,reef_weights
regions=["Global"]+FORECAST_PROVINCES     #user 2026-11-03
col_scen={"fact":"#d62728","cf":"black"}
lab_scen={"fact":"Forecast","cf":"Counterfactual forecast"}
col_thr={0:"#2a78d6",1:"#eb6834"}
variables=[("DHW","Peak DHW (°C-weeks)",[4,8]),("Bleaching","Peak heat-driven bleaching (% of colonies)",[10,30] if _V2 else [10,20])]

def exceedance_panel(ax,E,reg,var,lw=2):
	"""% of locations exceeding each level: forecast and counterfactual median, 95% range and the
	counterfactual's 99th percentile."""
	for scen in ["cf","fact"]:
		d=E[(E.region==reg)&(E.variable==var)&(E.scenario==scen)].sort_values("level")
		if not len(d):
			#no bleaching model in this region: empty panel
			ax.set_xlim(0,100)
			return
		if scen=="cf":
			ax.fill_between(d.level,d.p975,d.p99,color="0.85",lw=0)
		ax.fill_between(d.level,d.p025,d.p975,color=col_scen[scen],alpha=0.2 if scen=="fact" else 0.25,lw=0)
		ax.plot(d.level,d["median"],color=col_scen[scen],lw=lw,label=lab_scen[scen])
	ax.set_xlim(d.level.min(),d.level.max())

def fafr_panel(ax,M,reg,var,thresholds,lw=2,fontsize=7,min_n=10,marks=(0.5,)):
	"""% of exposed locations with FAFR at or above each threshold; values at the FAFR marks (default 0.5; 93 adds 0.8,
	dashed) marked and labelled. Thresholds with fewer than min_n exposed locations are listed in the legend but not drawn."""
	ys={x:[] for x in marks}
	for i,t in enumerate(thresholds):
		k=var + str(t)
		s=M if reg=="Global" else M[M.region==reg]
		ex="exposed_" + k + "_fact" + ("_50" if RULE=="p50" and ("exposed_" + k + "_fact_50") in s else "")
		fafr=s.loc[s[ex],"FAFR_" + k].values
		wt=reef_weights(s.loc[s[ex],"coord_id"].values)          #% of reef area (user 2026-11-26, coracle_utils.reef_weights)
		n=len(fafr)
		label=(("DHW ≥ " + str(t)) if var=="DHW" else ("Bleaching ≥ " + str(t) + "%")) + " (n=" + format(n,",") + ")"
		if n<min_n:
			ax.plot([],[],color=col_thr[i],lw=lw,label=label)
			continue
		pct=np.array([100*wt@(fafr>=x)/wt.sum() for x in far_thresholds])
		ax.plot(far_thresholds,pct,color=col_thr[i],lw=lw,label=label)
		for x in marks:
			ys[x].append(pct[np.isclose(far_thresholds,x)][0])
			ax.plot(x,ys[x][-1],"o",color=col_thr[i],ms=5 if lw>=2 else 3.5,mec="white",mew=1 if lw>=2 else 0.6)
	#values at each mark: label above the point for the higher curve, below for the lower
	for x in marks:
		for i,y in enumerate(ys[x]):
			above=y>=max(ys[x]) if i==0 else y>ys[x][0]
			ax.annotate(str(round(y)) + "%",(x,y),xytext=(6,4 if above else -11) if fontsize>=7 else (4,3 if above else -8),textcoords="offset points",fontsize=fontsize,color="0.2")
		ax.axvline(x,color="0.8" if x==0.5 else "0.55",lw=0.6,ls=":" if x==0.5 else "--",zorder=0)
	ax.set_xlim(0,1)

def spec_args(argv):
	"""Impact-model spec from the arguments: (spec or None, file suffix, figure folder)."""
	spec=next((a for a in argv if a in ("v2_mixed","v2_linear")),None)
	figdir="figs/Nino_forecast/" + (spec + "/" if spec else "")
	os.makedirs(figdir,exist_ok=True)
	return spec,"" if spec is None else "_" + spec,figdir

if __name__=="__main__":
	run_both_rules()
	tag=sys.argv[1]
	SPEC,SUF,FIGDIR=spec_args(sys.argv[2:])
	E=pd.read_csv("data/exceedance_curves_pixels_" + tag + SUF + ".csv")
	M=pd.read_csv("data/pixel_metrics_" + tag.split("_leads")[0] + SUF + ".csv")
	#Global figure only (user 2026-11-02: the regional curves are in 35's combined SI figures)
	for reg in ["Global"]:
		fig,axs=plt.subplots(2,2,figsize=(WIDTH,5.8))
		for j,(var,xlabel,thresholds) in enumerate(variables):
			exceedance_panel(axs[0,j],E,reg,var)
			axs[0,j].set_xlabel(xlabel,fontsize=7)
			fafr_panel(axs[1,j],M,reg,var,thresholds)
			axs[1,j].set_xlabel("Fraction of attributable forecast risk threshold",fontsize=7)
			axs[1,j].legend(fontsize=7,frameon=False,loc="best")
		for i,ax in enumerate(axs.ravel()):
			ax.set_ylim(0,100)
			ax.grid(axis="y",color="0.92",lw=0.5)
			ax.spines[["top","right"]].set_visible(False)
			ax.tick_params(labelsize=7)
			ax.text(-0.02,1.03,"abcd"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER)
		axs[0,0].set_ylabel("Reef area exceeding level (%)",fontsize=7)
		axs[1,0].set_ylabel("Exposed reef area at or above threshold (%)",fontsize=7)
		h,l=axs[0,0].get_legend_handles_labels()
		fig.legend(h[::-1],l[::-1],fontsize=7,frameon=False,loc="upper center",ncol=2)
		fig.tight_layout(rect=(0,0,1,0.96))
		fig.savefig(FIGDIR + "exceedance_FAFR_" + reg + "_pixels_" + tag + RSX + ".png",dpi=300)
		plt.close(fig)
	print("Saved " + FIGDIR + "exceedance_FAFR_Global_pixels_" + tag + RSX + ".png")
