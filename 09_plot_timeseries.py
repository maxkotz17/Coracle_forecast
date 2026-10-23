import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figstyle()
from matplotlib.lines import Line2D
import sys
from coracle_utils import *

#Forecast vs counterfactual-forecast time series by region:
# row 1: % of sites with DHW >= 4 (solid) and >= 8 (dashed)
# row 2: % of sites with bleaching >= 10%, global (solid) and regional (dotted) impact model
#Shading: 5-95% range across members (and impact-model coefficient draws) for the solid lines
#pixels mode (all forecast locations, 19_pixels_aggregate.py): row 2 shows bleaching >= 10% (solid)
#and >= 20% (dashed), global impact model only
#Usage: python 09_plot_timeseries.py <tag, e.g. 2026-10_dGMT2025_coraltemp> [pixels]

tag=sys.argv[1]
pixels=len(sys.argv)>2 and sys.argv[2]=="pixels"
if pixels:
	ts=pd.read_csv(OUT_DIR + "region_timeseries_pixels_" + tag + ".csv",parse_dates=["month"]).rename(columns={"nlocations":"nsites"})
	dhw=ts[ts.variable=="DHW"]
	bl=ts[ts.variable=="Bleaching"].assign(model=lambda d: np.where(d.threshold==10,"global","b20"))
	bl_series=[("global","-"),("b20","--")]
	unit="Reef locations"
else:
	dhw=pd.read_csv(OUT_DIR + "region_DHW_timeseries_" + tag + ".csv",parse_dates=["month"])
	bl=pd.read_csv(OUT_DIR + "region_bleaching_timeseries_" + tag + ".csv",parse_dates=["month"])
	bl_series=[("global","-"),("regional",":")]
	unit="Sites"

if pixels:
	regions=["Global","Caribbean","Coral_Triangle_S","Coral_Triangle_NE","East_Africa","GBR","SW_Pacific"]
else:
	regions=["Global","Caribbean","Coral_Triangle","East_Africa","GBR","SW_Pacific"]
labels={"Global":"Global","Caribbean":"Caribbean","Coral_Triangle":"Coral Triangle","East_Africa":"East Africa",
	"Coral_Triangle_S":"Southern Coral Triangle","Coral_Triangle_NE":"N. & E. Coral Triangle",
	"GBR":"Great Barrier Reef","SW_Pacific":"SW Pacific"}
col={"fact":"#eb6834","cf":"#2a78d6"}

#Two bands of regions (3 or 4 per band), each region a DHW panel above a bleaching panel
ncol=3 if len(regions)<=6 else 4
fig,grid=plt.subplots(4,ncol,figsize=(WIDTH,7.6),sharex=True)
for j,reg in enumerate(regions):
	r0=2*(j//ncol)
	ax_d=grid[r0,j%ncol]
	ax_b=grid[r0+1,j%ncol]
	for scen in ["fact","cf"]:
		for t,ls in [(4,"-"),(8,"--")]:
			d=dhw[(dhw.region==reg)&(dhw.scenario==scen)&(dhw.threshold==t)].sort_values("month")
			ax_d.plot(d.month,d["median"],color=col[scen],ls=ls,lw=1.5)
			if t==4:
				ax_d.fill_between(d.month,d.p05,d.p95,color=col[scen],alpha=0.15,lw=0)
		for model,ls in bl_series:
			d=bl[(bl.region==reg)&(bl.scenario==scen)&(bl.model==model)].sort_values("month")
			ax_b.plot(d.month,d["median"],color=col[scen],ls=ls,lw=1.5)
			if model=="global":
				ax_b.fill_between(d.month,d.p05,d.p95,color=col[scen],alpha=0.15,lw=0)
	n=int(dhw.loc[dhw.region==reg,"nsites"].iloc[0])
	ax_d.text(0.03,0.97,labels[reg] + " (n=" + format(n,",") + ")",transform=ax_d.transAxes,va="top",fontsize=7)
	for ax in [ax_d,ax_b]:
		ax.set_ylim(-3,103)
		ax.spines[["top","right"]].set_visible(False)
		ax.grid(axis="y",color="0.9",lw=0.5)
		ax.tick_params(labelsize=7)
		if j%ncol>0:
			ax.tick_params(labelleft=False)
	#Month labels under each band of regions
	ax_b.tick_params(labelbottom=True)
	ax_b.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b\n%Y"))
	ax_b.xaxis.set_major_locator(matplotlib.dates.MonthLocator(bymonth=[1,4,7,10]))
#Hide unused slots in the last band
for j in range(len(regions),2*ncol):
	grid[2,j%ncol].set_visible(False)
	grid[3,j%ncol].set_visible(False)
for r in [0,2]:
	grid[r,0].set_ylabel(("Exceeding DHW threshold (%)" if pixels else unit + " exceeding DHW threshold (%)"),fontsize=7)
	grid[r+1,0].set_ylabel(("Exceeding bleaching threshold (%)" if pixels else unit + " with bleaching ≥10% (%)"),fontsize=7)
handles=[Line2D([],[],color=col["fact"],lw=1.5,label="Forecast"),
	Line2D([],[],color=col["cf"],lw=1.5,label="Counterfactual forecast")]
if pixels:
	handles+=[Line2D([],[],color="0.3",ls="-",lw=1.5,label="DHW ≥ 4 / bleaching ≥ 10%"),
		Line2D([],[],color="0.3",ls="--",lw=1.5,label="DHW ≥ 8 / bleaching ≥ 20%")]
else:
	handles+=[Line2D([],[],color="0.3",ls="-",lw=1.5,label="DHW ≥ 4 / global impact model"),
		Line2D([],[],color="0.3",ls="--",lw=1.5,label="DHW ≥ 8"),
		Line2D([],[],color="0.3",ls=":",lw=1.5,label="Regional impact model")]
fig.legend(handles=handles,loc="lower center",ncol=(4 if pixels else 3),fontsize=7,frameon=False,bbox_to_anchor=(0.5,-0.01))
fig.tight_layout(rect=(0,0.06,1,1))
fname="figs/timeseries_" + ("pixels_" if pixels else "") + tag + ".png"
fig.savefig(fname,dpi=300,bbox_inches="tight")
print("Saved " + fname)
