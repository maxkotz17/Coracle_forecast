import os
import sys
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from skillplots import leads
apply_figstyle()

#Figure 1 (user 2026-12-06), two versions to choose from with the co-authors: skill_overview_pastonly.png and skill_overview_leaveout.png.
# a      % of coral reef area (Coral/Algae) with DHW >= 4, observed and in every initialisation (98; static bias adjustment of the forecasts, 50% of 25 members)
# b-d    SEDI for DHW >= 4, bleaching >= 10% (five provinces) and bleaching >= 30% (without the NW Pacific) by lead month: 50% rule and tuned k, climatology with the
#        same rule dashed, filled = significantly better than it (paired permutation swapping whole years, one-sided 5%); diamonds = that climatology never predicts an event (SEDI
#        undefined), tested against no skill. "Obs." = observed DHW through the impact models.
#Past-only: test years 2016-2024; leave-out: all hindcast years (DHW 1985 - April 2026, bleaching surveys 1987-2024). Full scores: 78.
#Usage: python 108_plot_skill_overview.py -> figs/hindcast_validation/v2_mixed/skill/

FIG="figs/hindcast_validation/v2_mixed/skill/"
os.makedirs(FIG,exist_ok=True)
C50,CK="0.6","#d62828"
XO=-0.6
G=pd.read_csv("data/skill/global_extent_by_init.csv",parse_dates=["init","target"])
G=G[G.threshold==4]
SRC={"pastonly":["data/skill/dhw4/skill_pastonly.csv","model_outputs/past_only/t10/skill_vs_clim.csv","model_outputs/past_only/t30/skill_vs_clim.csv"],
	"leaveout":["data/skill/dhw4/skill_leaveout.csv","model_outputs/v2_mixed/l5yo/skill_vs_clim.csv","model_outputs/v2_mixed/l5yo/t30/skill_vs_clim.csv"]}
TIT=["Heat exposure (DHW ≥ 4 °C-weeks)","Bleaching (≥ 10% of colonies)","Severe bleaching (≥ 30% of colonies)"]
PERIOD={"pastonly":["past-only test, 2016–2024"]*3,"leaveout":["leave-out test, 1985–2026"]+["leave-out test, 1987–2024"]*2}
for design,files in SRC.items():
	fig=plt.figure(figsize=(WIDTH,4.25))
	gs=gridspec.GridSpec(2,3,figure=fig,height_ratios=[1.05,1],hspace=0.52,wspace=0.16,left=0.075,right=0.925,top=0.945,bottom=0.16)
	ax=fig.add_subplot(gs[0,:])
	t0,t1=pd.Timestamp("2005-01-01"),G.target.max()
	ax.axvspan(pd.Timestamp("2026-05-01"),t1+pd.Timedelta(days=20),color="0.93",lw=0,zorder=0)     #2026/27 forecast period
	cmap=plt.get_cmap("viridis_r",7)
	segs,cols=[],[]
	for init,d in G[G.init>=t0].groupby("init"):
		d=d.sort_values("lead_month")
		x,y=matplotlib.dates.date2num(d.target),d.fc_pct.values
		segs+=[[(x[k],y[k]),(x[k+1],y[k+1])] for k in range(len(x)-1)]
		cols+=[cmap(l-1) for l in d.lead_month.values[1:]]
	ax.add_collection(LineCollection(segs,colors=cols,linewidths=0.6,alpha=0.8))
	O=G[G.target>=t0].dropna(subset=["obs_pct"]).drop_duplicates("target").sort_values("target")
	ax.plot(O.target,O.obs_pct,color="k",lw=1.4,zorder=3,label="Observed (CoralTemp)")
	ax.set_xlim(t0,t1+pd.Timedelta(days=20))
	ax.set_ylim(0,None)
	ax.set_ylabel("Reef area with DHW ≥ 4 (%)")
	ax.legend(frameon=False,loc="upper left")
	p=ax.get_position()
	cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=matplotlib.colors.BoundaryNorm(np.arange(0.5,8.5),7)),cax=fig.add_axes([p.x1+0.01,p.y0,0.01,p.height]),ticks=leads)
	cb.set_label("Forecast lead month")
	cb.ax.minorticks_off()
	axes=[ax]
	for i,(f,t) in enumerate(zip(files,TIT)):
		ax=fig.add_subplot(gs[1,i])
		T=pd.read_csv(f)
		T=T[(T.design==design)&(T.stratum=="All")]
		for m,c,lw in [("sedi_P1",C50,1.2),("sedi_P2",CK,1.6)]:
			d=T[T.metric==m].sort_values("lead")
			x=np.where(d.lead==0,XO,d.lead)
			ax.plot(x,d.value,color=c,lw=lw,zorder=3 if m=="sedi_P2" else 2)
			nv=(d.clim_never.astype(str)=="True").values
			f=(d.significant.astype(str)=="True").values
			for mk,q in (("o",~nv),("D",nv)):
				ax.scatter(x[q],d.value.values[q],s=11,marker=mk,color=c,facecolors=np.where(f[q],c,"white"),linewidths=0.8,zorder=4)
			if d.clim.notna().any():
				ax.axhline(d.clim.dropna().iloc[0],color=c,ls="--",lw=0.8,zorder=1)
		ax.set_xticks(x)
		ax.set_xticklabels(["Obs." if l==0 else str(l) for l in d.lead])
		ax.set_xlabel("Forecast lead month")
		ax.set_title(t + "\n" + PERIOD[design][i],fontsize=7,pad=4,linespacing=1.3)
		ax.set_ylim(0,1.02)
		ax.set_yticks(np.arange(0,1.01,0.2))
		if i:
			ax.set_yticklabels([])
		else:
			ax.set_ylabel("SEDI")
		axes.append(ax)
	for a,l in zip(axes,"abcd"):
		a.spines[["top","right"]].set_visible(False)
		a.grid(axis="y",color="0.92",lw=0.5)
		a.text(-0.01,1.05,l,transform=a.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
	pt=lambda **k:Line2D([],[],color="0.3",lw=0,ms=3.5,**k)
	fig.legend([Line2D([],[],color=CK,lw=1.6),Line2D([],[],color=C50,lw=1.2),Line2D([],[],color="0.3",ls="--",lw=0.8),pt(marker="o"),pt(marker="o",mfc="white"),pt(marker="D",ms=3.2)],
		["Tuned k","50% rule","Climatology (same rule)","p < 0.05","Not significant","Climatology never predicts events"],frameon=False,loc="lower center",ncol=6,fontsize=6.2,handlelength=1.8,columnspacing=1.4)
	fig.savefig(FIG + "skill_overview_" + design + ".png",dpi=300)
	plt.close(fig)
	print("Saved",FIG + "skill_overview_" + design + ".png")
