import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figstyle()
import sys
import os

#% of sites whose fraction of attributable forecast risk (FAFR) exceeds a threshold, globally:
# a: DHW >= 4 and >= 8; b: bleaching >= 10% and >= 20% (global impact model)
#Run locally on 13_forecast_stats.py output.
#Usage: python 14_plot_FAFR_curves.py <tag_leads, e.g. 2026-10_dGMT2025_coraltemp_leads2-7>

tag=sys.argv[1]
C=pd.read_csv("data/FAFR_curves_" + tag + ".csv")
C=C[C.region=="Global"]
col={0:"#2a78d6",1:"#eb6834"}

fig,axs=plt.subplots(1,2,figsize=(WIDTH,3.0),sharey=True)
for ax,(var,thresholds,unit) in zip(axs,[("DHW",[4,8]," °C-weeks"),("Bleaching",[10,20],"%")]):
	for i,t in enumerate(thresholds):
		d=C[(C.variable==var)&(C.threshold==t)].sort_values("FAFR_threshold")
		label=("DHW ≥ " + str(t)) if var=="DHW" else ("Bleaching ≥ " + str(t) + "%")
		ax.plot(d.FAFR_threshold,d.pct_sites,color=col[i],lw=2,label=label)
		y=d.loc[np.isclose(d.FAFR_threshold,0.5),"pct_sites"].iloc[0]
		ax.plot(0.5,y,"o",color=col[i],ms=5,mec="white",mew=1)
		ax.annotate(str(round(y)) + "%",(0.5,y),xytext=(6,4),textcoords="offset points",fontsize=7,color="0.2")
	ax.axvline(0.5,color="0.8",lw=0.6,ls=":",zorder=0)
	ax.set_xlim(0,1)
	ax.set_ylim(0,100)
	ax.set_xlabel("Fraction of attributable forecast risk threshold",fontsize=7)
	ax.legend(fontsize=7,frameon=False,loc="upper right")
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.spines[["top","right"]].set_visible(False)
	ax.tick_params(labelsize=7)
for i,ax in enumerate(axs):
	ax.text(-0.02,1.03,"ab"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER)
axs[0].set_ylabel("Sites exceeding threshold (%)",fontsize=7)
fig.tight_layout()
os.makedirs("figs/Nino_forecast",exist_ok=True)
fig.savefig("figs/Nino_forecast/FAFR_curves_" + tag + ".png",dpi=300)
print("Saved figs/Nino_forecast/FAFR_curves_" + tag + ".png")
