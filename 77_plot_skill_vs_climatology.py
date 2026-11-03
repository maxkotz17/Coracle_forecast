import sys
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skillplots import leads,bleach_regions,rlab,rcol
apply_figstyle()

#Skill against the flat leave-one-year-out climatology at three levels of aggregation (user 2026-11-01; 75, 76):
# a-c DHW >= 4, cell level (76): ROC area, SEDI (>= 50% of members), Brier skill score; all / El Nino / non-El Nino
# d-f bleaching >= 10%, all surveys pooled (75): ROC area, SEDI (regionally tuned k), Brier skill score; lead 0 = observed DHW
# g timing: anomaly correlation of region-season mean % bleached, observed vs predicted on the same surveys
#   (within-site anomalies), per coral reef province and pooled over regions (75)
#   (per-region lines without significance markers: two or three events dominate a region's series)
# h, i site level within a season: ROC area over pairs of surveys in the same region-season, all / El Nino / non-El
#   Nino (h) and per region (i; no significance markers: too few independent seasons per region)
# l timing at individual sites: SEDI within sites against zero, pooled and per region
# j, k as h, i for the SEDI within province-seasons (observed number of bleached surveys called yes from the top of the score)
#Filled markers: forecast significantly better than the climatology (paired year-swap permutation, one-sided, 95th percentile);
#dashed: climatology (BSS: 0 by definition; timing: the climatology's own anomaly correlation, ~0).
#Usage: python 77_plot_skill_vs_climatology.py [spec, default v2_mixed] -> figs/hindcast_validation/<spec>/skill_vs_climatology.png

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
OUT="model_outputs/" + SPEC + "/"
DD=pd.read_csv("data/skill/dhw_vs_clim.csv")
BB=pd.read_csv(OUT + "skill_vs_clim.csv")
TT=pd.read_csv(OUT + "timing_anomcorr.csv")
WW=pd.read_csv(OUT + "within_season_roc.csv")
scol={"All":"k","El Nino":"#eb6834","non-El Nino":"#1baf7a"}
slab={"All":"All","El Nino":"El Niño","non-El Nino":"Non-El Niño"}
X=np.arange(0,8)

def line(ax,x,v,sig,c,lab,lw=1.2,zorder=2):
	ax.plot(x,v,color=c,lw=lw,label=lab,zorder=zorder)
	ax.scatter(x,v,s=9,color=c,facecolors=np.where(sig,c,"white"),linewidths=0.8,zorder=zorder+1)
def panel(ax,T,key,groups,metric=None,obs=True,clim=True,test=True):
	"""Forecast (and lead 0) per group with significance; climatology dashed (its lead-1 value: the same surveys)."""
	for g in groups:
		d=T[(T[key]==g)&((T.metric==metric) if metric else True)].set_index("lead").reindex(X if obs else leads)
		c=scol.get(g,rcol.get(g,"k"))
		sig=d.significant.fillna(False).values.astype(bool) if test else np.ones(len(d),bool)
		if metric and metric.startswith("sedi"):
			sig&=(d.value>0).values
		line(ax,d.index,d.value.values,sig,c,slab.get(g,rlab.get(g,g)),lw=1.8 if g in ["All","Global"] and key=="region" else 1.2)
		if clim:
			ax.axhline(d.clim.get(1,np.nan),color=c,ls="--",lw=0.7,zorder=0)
	ax.set_xticks(X if obs else leads)
	if obs:
		ax.set_xticklabels(["Obs."]+[str(l) for l in leads])
	ax.set_xlabel("Forecast lead month")

fig,axs=plt.subplots(4,3,figsize=(WIDTH,9.4))
S3=list(scol)
#Row 1: DHW
panel(axs[0,0],DD,"stratum",S3,"roc",obs=False)
panel(axs[0,1],DD,"stratum",S3,"sedi",obs=False)
panel(axs[0,2],DD,"stratum",S3,"bss",obs=False,clim=False)
axs[0,0].set_ylabel("ROC area (DHW ≥ 4)")
axs[0,1].set_ylabel("SEDI (DHW ≥ 4)")
axs[0,2].set_ylabel("Brier skill score (DHW ≥ 4)")
#Row 2: bleaching pooled
panel(axs[1,0],BB,"stratum",S3,"roc")
panel(axs[1,1],BB,"stratum",S3,"sedi_P2")
panel(axs[1,2],BB,"stratum",S3,"bss",clim=False)
axs[1,0].set_ylabel("ROC area (bleaching ≥ 10%)")
axs[1,1].set_ylabel("SEDI (bleaching ≥ 10%)")
axs[1,2].set_ylabel("Brier skill score (bleaching ≥ 10%)")
#Row 3: timing and within-season
treg=[r for r in bleach_regions if (TT.region==r).any()]
panel(axs[2,0],TT,"region",treg,clim=False,test=False)
panel(axs[2,0],TT,"region",["All"],clim=False)
axs[2,0].set_ylabel("Anomaly correlation (province-season % bleached)")
axs[2,0].set_ylim(-0.75,1.02)
panel(axs[2,1],WW,"stratum",S3,"roc_within_season")
axs[2,1].set_ylabel("ROC area within province-seasons")
#No significance per region (user 2026-11-01): two or three seasons hold most of a region's pairs (GBR 2016: 36%,
#WIO 2016: 52%), so the swap test cannot be calibrated; all markers filled, caption explains
wreg=[r for r in bleach_regions if (WW.stratum==r).any()]
panel(axs[2,2],WW,"stratum",wreg,"roc_within_season",test=False)
axs[2,2].set_ylabel("ROC area within province-seasons")
#Row 4: SEDI within province-seasons
panel(axs[3,0],WW,"stratum",S3,"sedi_within_season")
panel(axs[3,1],WW,"stratum",wreg,"sedi_within_season",test=False)
axs[3,0].set_ylabel("SEDI within province-seasons")
axs[3,1].set_ylabel("SEDI within province-seasons")
#l: timing at individual sites, SEDI within sites against zero (75), pooled (test) and per region (no markers)
ST=pd.read_csv(OUT + "within_site_sedi.csv")
panel(axs[3,2],ST,"region",[r for r in bleach_regions if (ST.region==r).any()],clim=False,test=False)
panel(axs[3,2],ST,"region",["All"],clim=False)
axs[3,2].set_ylabel("SEDI within sites (bleaching ≥ 10%)")
for ax in [axs[0,0],axs[1,0],axs[2,1],axs[2,2]]:
	ax.axhline(0.5,color="0.6",lw=0.5)
for ax in [axs[0,1],axs[0,2],axs[1,1],axs[1,2],axs[2,0],axs[3,0],axs[3,1],axs[3,2]]:
	ax.axhline(0,color="0.6",lw=0.5)
axs[0,0].legend(frameon=False,loc="lower left",fontsize=6)
from matplotlib.lines import Line2D
h=[Line2D([],[],color="k",lw=1.8)]+[Line2D([],[],color=rcol[r],lw=1.2) for r in treg]
axs[2,0].legend(h,["Pooled"]+[rlab[r] for r in treg],frameon=False,loc="lower left",fontsize=5.5,ncol=2,handlelength=1.2)
axs[0,1].legend([Line2D([],[],color="0.3",ls="--",lw=0.7)],["Climatology"],frameon=False,loc="lower left",fontsize=6)
for i,ax in enumerate(axs.ravel()):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.02,1.04,"abcdefghijkl"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.tight_layout(h_pad=1.2,w_pad=1.0)
import os
os.makedirs("figs/hindcast_validation/" + SPEC,exist_ok=True)
fig.savefig("figs/hindcast_validation/" + SPEC + "/skill_vs_climatology.png",dpi=300)
print("Saved figs/hindcast_validation/" + SPEC + "/skill_vs_climatology.png")
