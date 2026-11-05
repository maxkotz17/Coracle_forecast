import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figstyle()
from matplotlib.lines import Line2D
import sys
import os
from coracle_utils import *

#Forecast vs counterfactual-forecast time series: left half DHW (% exceeding DHW >= 4 solid, >= 8
#dashed), right half bleaching (% with bleaching >= 10%, global (solid) and regional (dotted) impact
#model). Large upper panels: global; below each, the regions in a 2-column block.
#Shading: 5-95% range across members (and impact-model coefficient draws) for the solid lines
#pixels mode (all forecast locations, 19_pixels_aggregate.py): row 2 shows bleaching >= 10% (solid)
#and >= 20% (dashed), global impact model only
#Usage: python 09_plot_timeseries.py <tag, e.g. 2026-10_dGMT2025_coraltemp> [pixels] [spec] [rule=k|p50|kn]
#Two forecast products for the v2 specs (19 rule column; user 2026-10-30, DHW k 2026-11-02), one figure each: rule=p50
#(conservative: % of locations where >= 50% of members / realisations reach the threshold; no shading)
#-> timeseries_pixels_<tag>_p50.png, rule=k (expected extent: fraction of members / realisations >= the k tuned per region
#and lead to frequency bias 1, DHW 79 and bleaching 41; no shading (user 2026-11-04: the range of the leave-one-year-out k
#is small next to the realisation uncertainty and gave a false sense of confidence; 19 still writes it as p05 / p95); no
#shading in any time-series figure (user 2026-11-04)
#-> timeseries_pixels_<tag>_k.png. Without rule= both are made. Regions = coral reef provinces (63/70), labels as Figure 1
#(skillplots.rlab); bleaching panels only for regions with an impact model, n = locations with a model.
#spec (v2_mixed / v2_linear; pixels only): bleaching of the impact models of 53 (19 <tag> <spec>) -> figs/Nino_forecast/<spec>/

tag=sys.argv[1]
pixels=len(sys.argv)>2 and sys.argv[2]=="pixels"
SPEC=next((a for a in sys.argv[2:] if a in ("v2_mixed","v2_linear")),None)
SUF="" if SPEC is None else "_" + SPEC
FIGDIR="figs/Nino_forecast/" + (SPEC + "/" if SPEC else "")
os.makedirs(FIGDIR,exist_ok=True)
#Outputs on the HPC, or copies in data/ when run locally
IN_DIR=OUT_DIR if os.path.exists(OUT_DIR) else "data/"
if pixels:
	ts=pd.read_csv(IN_DIR + "region_timeseries_pixels_" + tag + SUF + ".csv",parse_dates=["month"]).rename(columns={"nlocations":"nsites"})
	RULE=next((a.split("=")[1] for a in sys.argv[2:] if a.startswith("rule=")),None)
	if "rule" in ts.columns and RULE is None:
		import subprocess
		for r in ["k","p50","kn"]:     #kn: nested k (19, user 2026-11-05)
			subprocess.run([sys.executable,sys.argv[0]]+sys.argv[1:]+["rule=" + r],check=True)
		sys.exit(0)
	if "rule" in ts.columns:
		ts=ts[ts.rule==RULE]
	dhw=ts[ts.variable=="DHW"]
	bl=ts[ts.variable=="Bleaching"].assign(model=lambda d: np.where(d.threshold==10,"global","b20"))
	#second bleaching threshold: 20% (coracle_v1) or 30% (v2 specs; 19 <tag> <spec>)
	BL2=int(ts.loc[(ts.variable=="Bleaching")&(ts.threshold!=10),"threshold"].iloc[0])
	bl_series=[("global","-"),("b20","--")]
	unit="Reef locations"
else:
	dhw=pd.read_csv(IN_DIR + "region_DHW_timeseries_" + tag + ".csv",parse_dates=["month"])
	bl=pd.read_csv(IN_DIR + "region_bleaching_timeseries_" + tag + ".csv",parse_dates=["month"])
	bl_series=[("global","-"),("regional",":")]
	unit="Sites"

if pixels:
	regions=(["Global"]+FORECAST_PROVINCES if SPEC else ["Global","Caribbean","East_Africa","Coral_Triangle_S","Coral_Triangle_NE","GBR","SW_Pacific"])
else:
	regions=["Global","Caribbean","East_Africa","Coral_Triangle","GBR","SW_Pacific"]
from skillplots import rlab
labels={"Global":"Global","Caribbean":"Tropical Atlantic" if SPEC else "Caribbean","NW_Pacific":"NW Pacific",
	"Western_Indian_Ocean":"Western Indian Ocean","Red_Sea":"Red Sea & Arabia","Tropical_Eastern_Pacific":"Tropical Eastern Pacific","Coral_Triangle":"Coral Triangle","East_Africa":"East Africa",
	"Coral_Triangle_S":"Southern Coral Triangle","Coral_Triangle_NE":"N. & E. Coral Triangle",
	"GBR":"Great Barrier Reef","SW_Pacific":"SW Pacific & E Indo-Pacific" if SPEC else "SW Pacific"}
col={"fact":"tab:red","cf":"tab:blue"}

import matplotlib.gridspec as gridspec

def plot_series(ax,var,reg):
	"""Forecast and counterfactual time series of one variable (DHW or bleaching) for one region."""
	for scen in ["fact","cf"]:
		if var=="DHW":
			series=[(dhw[(dhw.region==reg)&(dhw.scenario==scen)&(dhw.threshold==t)],ls,t==4) for t,ls in [(4,"-"),(8,"--")]]
		else:
			series=[(bl[(bl.region==reg)&(bl.scenario==scen)&(bl.model==m)],ls,m=="global") for m,ls in bl_series]
		for d,ls,shade in series:
			d=d.sort_values("month")
			ax.plot(d.month,d["median"],color=col[scen],ls=ls,lw=1.2)
	ax.set_ylim(-3,103)
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.9",lw=0.5)
	ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b\n%Y"))
	#Ticks every 3 months from the first forecast month (initialization), e.g. Oct/Jan/Apr or May/Aug/Nov
	ax.set_xticks(sorted(dhw.month.unique())[::3])

if SPEC:
	labels.update(rlab)
def nlabel(reg,sep=" ",var="DHW"):
	"""Region label with the number of locations (bleaching: locations with a model reaching each threshold)."""
	d=dhw if var=="DHW" else bl
	n=d[d.region==reg].groupby("threshold").nsites.first()
	if len(n)>1 and n.nunique()>1:
		return labels[reg] + sep + "(n=" + "; ".join(format(int(v),",") + " for ≥ " + str(t) + "%" for t,v in n.items()) + ")"
	return labels[reg] + sep + "(n=" + format(int(n.iloc[0]),",") + ")"

#Layout: two halves (DHW, bleaching), each a large global panel above the regions in 2 columns
subregions=regions[1:]
nrow=int(np.ceil(len(subregions)/2))
fig=plt.figure(figsize=(WIDTH,2.3+1.55*nrow))
outer=gridspec.GridSpec(1,2,figure=fig,wspace=0.18,left=0.08,right=0.99,top=0.97,bottom=0.09)
letters=iter("abcdefghijklmnopqrstuvwxyz")
axes={}
for h,(var,ylabel) in enumerate([("DHW","Exceeding DHW threshold (%)"),
		("Bleaching","Exceeding bleaching threshold (%)" if pixels else unit + " with bleaching ≥10% (%)")]):
	inner=gridspec.GridSpecFromSubplotSpec(1+nrow,2,subplot_spec=outer[h],height_ratios=[1.5]+[1]*nrow,hspace=0.35,wspace=0.12)
	ax=fig.add_subplot(inner[0,:])
	plot_series(ax,var,"Global")
	ax.text(0.02,0.95,nlabel("Global",var=var),transform=ax.transAxes,va="top")
	ax.set_ylabel(ylabel)
	axes[(var,"Global")]=ax
	for k,reg in enumerate(subregions):
		ax=fig.add_subplot(inner[1+k//2,k%2],sharex=axes[(var,"Global")])
		if pixels and var=="Bleaching" and not (bl.region==reg).any():
			#no impact model in this region (DHW and attribution only): panel left empty
			ax.axis("off")
			continue
		plot_series(ax,var,reg)
		#Headroom above 100% for the region label, so it never covers the data
		ax.set_ylim(-3,140)
		ax.set_yticks([0,25,50,75,100])
		ax.text(0.03,0.97,nlabel(reg,"\n",var),transform=ax.transAxes,va="top")
		if k%2==1:
			ax.tick_params(labelleft=False)
		below=subregions[k+2] if k+2<len(subregions) else None
		if below is not None and not (pixels and var=="Bleaching" and not (bl.region==below).any()):
			ax.tick_params(labelbottom=False)
		axes[(var,reg)]=ax
#Panel letters: global DHW, global bleaching, then DHW regions, then bleaching regions
order=[("DHW","Global"),("Bleaching","Global")]+[("DHW",r) for r in subregions]+[("Bleaching",r) for r in subregions]
for key in [k_ for k_ in order if k_ in axes]:
	axes[key].text(-0.02,1.03,next(letters),transform=axes[key].transAxes,fontweight="bold",fontsize=LETTER,ha="right")

handles=[Line2D([],[],color=col["fact"],lw=1.5,label="Forecast"),
	Line2D([],[],color=col["cf"],lw=1.5,label="Counterfactual forecast")]
if pixels:
	handles+=[Line2D([],[],color="0.3",ls="-",lw=1.5,label="DHW ≥ 4 / bleaching ≥ 10%"),
		Line2D([],[],color="0.3",ls="--",lw=1.5,label="DHW ≥ 8 / bleaching ≥ " + str(BL2) + "%")]
else:
	handles+=[Line2D([],[],color="0.3",ls="-",lw=1.5,label="DHW ≥ 4 / global impact model"),
		Line2D([],[],color="0.3",ls="--",lw=1.5,label="DHW ≥ 8"),
		Line2D([],[],color="0.3",ls=":",lw=1.5,label="Regional impact model")]
fig.legend(handles=handles,loc="lower center",ncol=(4 if pixels else 3),frameon=False,bbox_to_anchor=(0.5,0.0))
fname=FIGDIR + "timeseries_" + ("pixels_" if pixels else "") + tag + ("_" + RULE if pixels and RULE else "") + ".png"
fig.savefig(fname,dpi=300,bbox_inches="tight")
print("Saved " + fname)
