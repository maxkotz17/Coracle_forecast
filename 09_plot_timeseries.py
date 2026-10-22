import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import sys
from coracle_utils import *

#Forecast vs counterfactual-forecast time series by region:
# row 1: % of sites with DHW >= 4 (solid) and >= 8 (dashed)
# row 2: % of sites with bleaching >= 10%, global (solid) and regional (dotted) impact model
#Shading: 5-95% range across members (and impact-model coefficient draws) for the solid lines
#Usage: python 09_plot_timeseries.py <tag, e.g. 2026-10_dGMT2024_placeholder_2025>

tag=sys.argv[1]
dhw=pd.read_csv(OUT_DIR + "region_DHW_timeseries_" + tag + ".csv",parse_dates=["month"])
bl=pd.read_csv(OUT_DIR + "region_bleaching_timeseries_" + tag + ".csv",parse_dates=["month"])

regions=["Global","Caribbean","Coral_Triangle","East_Africa","GBR","SW_Pacific"]
labels={"Global":"Global","Caribbean":"Caribbean","Coral_Triangle":"Coral Triangle","East_Africa":"East Africa",
	"GBR":"Great Barrier Reef","SW_Pacific":"SW Pacific"}
col={"fact":"#eb6834","cf":"#2a78d6"}

fig,axs=plt.subplots(2,len(regions),figsize=(2.6*len(regions),5.2),sharex=True,sharey="row")
for j,reg in enumerate(regions):
	for scen in ["fact","cf"]:
		for t,ls in [(4,"-"),(8,"--")]:
			d=dhw[(dhw.region==reg)&(dhw.scenario==scen)&(dhw.threshold==t)].sort_values("month")
			axs[0,j].plot(d.month,d["median"],color=col[scen],ls=ls,lw=1.5)
			if t==4:
				axs[0,j].fill_between(d.month,d.p05,d.p95,color=col[scen],alpha=0.15,lw=0)
		for model,ls in [("global","-"),("regional",":")]:
			d=bl[(bl.region==reg)&(bl.scenario==scen)&(bl.model==model)].sort_values("month")
			axs[1,j].plot(d.month,d["median"],color=col[scen],ls=ls,lw=1.5)
			if model=="global":
				axs[1,j].fill_between(d.month,d.p05,d.p95,color=col[scen],alpha=0.15,lw=0)
	n=int(dhw.loc[dhw.region==reg,"nsites"].iloc[0])
	axs[0,j].text(0.03,0.97,labels[reg] + " (n=" + str(n) + ")",transform=axs[0,j].transAxes,va="top",fontsize=8)
	for ax in axs[:,j]:
		ax.spines[["top","right"]].set_visible(False)
		ax.grid(axis="y",color="0.9",lw=0.5)
		ax.tick_params(labelsize=7)
	axs[1,j].xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b\n%Y"))
	axs[1,j].xaxis.set_major_locator(matplotlib.dates.MonthLocator(bymonth=[1,4,7,10]))
axs[0,0].set_ylabel("Sites exceeding DHW threshold (%)",fontsize=8)
axs[1,0].set_ylabel("Sites with bleaching ≥10% (%)",fontsize=8)

handles=[Line2D([],[],color=col["fact"],lw=1.5,label="Forecast"),
	Line2D([],[],color=col["cf"],lw=1.5,label="Counterfactual forecast"),
	Line2D([],[],color="0.3",ls="-",lw=1.5,label="DHW ≥ 4 / global impact model"),
	Line2D([],[],color="0.3",ls="--",lw=1.5,label="DHW ≥ 8"),
	Line2D([],[],color="0.3",ls=":",lw=1.5,label="Regional impact model")]
fig.legend(handles=handles,loc="lower center",ncol=5,fontsize=8,frameon=False,bbox_to_anchor=(0.5,-0.01))
fig.tight_layout(rect=(0,0.05,1,1))
fig.savefig("figs/timeseries_" + tag + ".png",dpi=300,bbox_inches="tight")
print("Saved figs/timeseries_" + tag + ".png")
