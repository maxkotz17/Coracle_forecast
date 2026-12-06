import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from coracle_utils import provinces_for
from skillplots import leads,regions,rlab,rcol
apply_figstyle()

#SI: temporal skill (user 2026-12-06; the former panels b and e of the skill breakdown, legacy/94, plus bleaching >= 10%): SEDI within individual cells (DHW >= 4, per calendar month) or
#sites (bleaching, seasons), where the observed number of events of each cell / site is called in the years with the highest forecast, so only the timing is scored. Leave-out test.
#Pooled (black; filled = significantly above zero, years / seasons permuted within province) and per coral reef province (bleaching provinces without a test: a few seasons hold most
#events). >= 30% without the NW Pacific. Dashed (bleaching): the climatology, which only reflects the survey months of a site.
#Usage: python 94_plot_temporal_skill.py -> figs/hindcast_validation/v2_mixed/skill/temporal_skill.png

XO=-0.6
LO="model_outputs/v2_mixed/l5yo/"
fig,axs=plt.subplots(1,3,figsize=(WIDTH,2.35),sharey=True)
for i,(ax,f,title,thr) in enumerate(zip(axs,["data/skill/dhw4/within_site_sedi.csv",LO + "within_site_sedi.csv",LO + "t30/within_site_sedi.csv"],
		["DHW ≥ 4 °C-weeks","Bleaching ≥ 10%","Bleaching ≥ 30%"],[4,10,30])):
	T=pd.read_csv(f)
	dhw=i==0
	X=leads if dhw else np.r_[0,leads]
	for g in [r for r in regions if r in provinces_for("DHW" if dhw else "Bleaching",thr)]+["All"]:
		d=T[T.region==g].set_index("lead").reindex(X)
		x=np.where(X==0,XO,X)
		c,lw=("k",1.8) if g=="All" else (rcol[g],1.0)
		ax.plot(x,d.value,color=c,lw=lw,zorder=3 if g=="All" else 2)
		if g=="All" or dhw:
			ax.scatter(x,d.value,s=8,color=c,facecolors=np.where(d.significant.astype(bool),c,"white"),linewidths=0.7,zorder=4)
		if g=="All" and not dhw:
			ax.axhline(d.clim.iloc[0],color="k",ls="--",lw=0.7,zorder=0)
	ax.set_xticks(x)
	ax.set_xticklabels(["Obs." if v==0 else str(v) for v in X])
	ax.set_xlabel("Forecast lead month")
	ax.set_title(title,fontsize=7,pad=5)
	ax.axhline(0,color="0.6",lw=0.5)
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.03,1.05,"abc"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
axs[0].set_ylim(min(0,axs[0].get_ylim()[0]),1.02)
axs[0].set_ylabel("SEDI within cells / sites over time")
fig.legend([Line2D([],[],color="k",lw=1.8)]+[Line2D([],[],color=rcol[r],lw=1.0) for r in regions]+[Line2D([],[],color="k",ls="--",lw=0.7)],["Pooled"]+[rlab[r] for r in regions]+["Climatology (pooled)"],
	frameon=False,loc="lower center",ncol=7,fontsize=6,handlelength=1.4,columnspacing=1.1)
fig.tight_layout(rect=(0,0.07,1,1),w_pad=1.0)
fn="figs/hindcast_validation/v2_mixed/skill/temporal_skill.png"
fig.savefig(fn,dpi=300)
print("Saved",fn)
