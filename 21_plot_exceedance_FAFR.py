import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
import os

#Per region (and globally), for all forecast locations over the stats window:
# a, b: % of locations whose peak DHW / heat-driven bleaching exceeds each level, forecast vs
#       counterfactual forecast (as Coracle Extended Data Fig. 6: median, 95% range, and the
#       counterfactual's 99th percentile)
# c, d: % of locations with a fraction of attributable forecast risk (FAFR) at or above each
#       threshold, for DHW >= 4/8 and bleaching >= 10/20%
#Run locally on 20_exceedance_curves.py and 19_pixels_aggregate.py output.
#Usage: python 21_plot_exceedance_FAFR.py <tag_leads, e.g. 2026-10_dGMT2025_coraltemp_leads2-7>

tag=sys.argv[1]
E=pd.read_csv("data/exceedance_curves_pixels_" + tag + ".csv")
F=pd.read_csv("data/FAFR_curves_pixels_" + tag + ".csv")
regions=["Global","Caribbean","Coral_Triangle","East_Africa","GBR","SW_Pacific"]
col_scen={"fact":"#d62728","cf":"black"}
lab_scen={"fact":"Forecast","cf":"Counterfactual forecast"}
col_thr={0:"#2a78d6",1:"#eb6834"}
os.makedirs("figs",exist_ok=True)

for reg in regions:
	fig,axs=plt.subplots(2,2,figsize=(8,6.4))
	for j,(var,xlabel,thresholds,unit) in enumerate([("DHW","Peak DHW (°C-weeks)",[4,8],""),
			("Bleaching","Peak heat-driven bleaching (% of colonies)",[10,20],"%")]):
		#Exceedance curves
		ax=axs[0,j]
		for scen in ["cf","fact"]:
			d=E[(E.region==reg)&(E.variable==var)&(E.scenario==scen)].sort_values("level")
			if scen=="cf":
				ax.fill_between(d.level,d.p975,d.p99,color="0.85",lw=0)
			ax.fill_between(d.level,d.p025,d.p975,color=col_scen[scen],alpha=0.2 if scen=="fact" else 0.25,lw=0)
			ax.plot(d.level,d["median"],color=col_scen[scen],lw=2,label=lab_scen[scen])
		ax.set_xlim(d.level.min(),d.level.max())
		ax.set_xlabel(xlabel,fontsize=8)
		h,l=ax.get_legend_handles_labels()
		ax.legend(h[::-1],l[::-1],fontsize=7,frameon=False,loc="best")
		#FAFR curves
		ax=axs[1,j]
		ys=[]
		for i,t in enumerate(thresholds):
			d=F[(F.region==reg)&(F.variable==var)&(F.threshold==t)].sort_values("FAFR_threshold")
			label=("DHW ≥ " + str(t)) if var=="DHW" else ("Bleaching ≥ " + str(t) + "%")
			ax.plot(d.FAFR_threshold,d.pct_sites,color=col_thr[i],lw=2,label=label)
			ys.append(d.loc[np.isclose(d.FAFR_threshold,0.5),"pct_sites"].iloc[0])
			ax.plot(0.5,ys[-1],"o",color=col_thr[i],ms=5,mec="white",mew=1)
		#FAFR>0.5 values: label above the point for the higher curve, below for the lower
		for i,y in enumerate(ys):
			above=y>=max(ys) if i==0 else y>ys[0]
			ax.annotate(str(round(y)) + "%",(0.5,y),xytext=(6,4 if above else -11),textcoords="offset points",fontsize=7,color="0.2")
		ax.axvline(0.5,color="0.8",lw=0.6,ls=":",zorder=0)
		ax.set_xlim(0,1)
		ax.set_xlabel("Fraction of attributable forecast risk threshold",fontsize=8)
		ax.legend(fontsize=7,frameon=False,loc="best")
	for i,ax in enumerate(axs.ravel()):
		ax.set_ylim(0,100)
		ax.grid(axis="y",color="0.92",lw=0.5)
		ax.spines[["top","right"]].set_visible(False)
		ax.tick_params(labelsize=7)
		ax.text(-0.02,1.03,"abcd"[i],transform=ax.transAxes,fontweight="bold",fontsize=10)
	axs[0,0].set_ylabel("Reef locations exceeding level (%)",fontsize=8)
	axs[1,0].set_ylabel("Reef locations at or above threshold (%)",fontsize=8)
	fig.tight_layout()
	fig.savefig("figs/exceedance_FAFR_" + reg + "_pixels_" + tag + ".png",dpi=300)
	plt.close(fig)
print("Saved figs/exceedance_FAFR_<region>_pixels_" + tag + ".png for " + ", ".join(regions))
