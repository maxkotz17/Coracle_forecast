import sys
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.collections import LineCollection
apply_figstyle()

#Main "forecast system skill" figure (run locally on copies of the skill outputs in data/skill/ and model_outputs/):
# a: global % of reef cells with DHW >= 4: observed CoralTemp (black) and each forecast initialization's
#    7-month trajectory (% of cells where >= 50% of members 0-24 reach DHW >= 4), segments coloured by lead month
# b: anomaly correlation of the global % of cells with DHW >= 4 (member median vs observed), El Nino vs
#    non-El Nino target months; dashed: persistence (no heat after initialization; undefined from lead 4, when the
#    84-day window holds no observed heat) (24_skill_metrics.py)
# c: ROC area of forecast DHW >= 4 (cell level, all reef cells), all / El Nino / non-El Nino target months (32_dhw_roc.py);
#    per El Nino event in a separate SI figure (figs/dhw_roc_events.png)
# d: ROC area of modelled heat-driven bleaching for surveys with >= 10% bleaching, all / El Nino / non-El Nino
#    (31_bleaching_roc_pooled.py)
# e: as d, per region, all years pooled within each region (temporal skill)
# c-e: dashed = climatological reference; "Obs." = observed DHW; 95% intervals from resampling target months (c)
#    or sites (d, e)

D="data/skill/"
G=pd.read_csv(D + "global_pct_by_init.csv",parse_dates=["init","target"])
G=G[G.threshold==4]
A=pd.read_csv(D + "skill_regional_pct.csv")
A=A[(A.region=="Global")&(A.threshold==4)]
Rd=pd.read_csv(D + "dhw_roc.csv")
Rd=Rd[Rd.threshold==4]
#Optional argument "regional": d, e with the regional impact models (31_bleaching_roc_pooled.py regional)
suffix="_" + sys.argv[1] if len(sys.argv)>1 else ""
Bp=pd.read_csv("model_outputs/bleaching_roc_pooled" + suffix + ".csv")
Br=pd.read_csv("model_outputs/bleaching_roc_by_region" + suffix + ".csv")

leads=np.arange(1,8)
#x position of the observed-DHW benchmark in d, e
xo=-0.6

fig=plt.figure(figsize=(WIDTH,7.6))
gs=gridspec.GridSpec(3,2,figure=fig,height_ratios=[1.0,1,1],hspace=0.42,wspace=0.28,left=0.08,right=0.93,top=0.97,bottom=0.07)
axa=fig.add_subplot(gs[0,:])
axb,axc=fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1])
axd,axe=fig.add_subplot(gs[2,0]),fig.add_subplot(gs[2,1])

#### a: time series ####
t0,t1=pd.Timestamp("2005-01-01"),pd.Timestamp("2025-12-01")
cmap=plt.get_cmap("viridis_r",7)
segs=[]
cols=[]
for init,d in G[(G.init>=t0)&(G.target<=t1)].groupby("init"):
	d=d.sort_values("lead_month")
	x=matplotlib.dates.date2num(d.target)
	y=d.fc_pct.values
	for k in range(len(x)-1):
		segs.append([(x[k],y[k]),(x[k+1],y[k+1])])
		cols.append(cmap(d.lead_month.values[k+1]-1))
lc=LineCollection(segs,colors=cols,linewidths=0.6,alpha=0.8)
axa.add_collection(lc)
O=G[(G.target>=t0)&(G.target<=t1)].drop_duplicates("target").sort_values("target")
axa.plot(O.target,O.obs_pct,color="k",lw=1.4,zorder=3,label="Observed (CoralTemp)")
axa.set_xlim(t0,t1)
axa.set_ylim(0,None)
axa.set_ylabel("Reef cells with DHW ≥ 4 (%)")
axa.legend(frameon=False,loc="upper left")
sm=plt.cm.ScalarMappable(cmap=cmap,norm=matplotlib.colors.BoundaryNorm(np.arange(0.5,8.5),7))
cb=fig.colorbar(sm,ax=axa,fraction=0.02,pad=0.01,ticks=leads,aspect=15)
cb.set_label("Forecast lead month")

#### b: anomaly correlation ####
scol={"El Nino":"#eb6834","non El Nino":"#1baf7a","non-El Nino":"#1baf7a","All":"k"}
slab={"El Nino":"El Niño","non El Nino":"Non-El Niño","non-El Nino":"Non-El Niño","All":"All surveys"}
slab_c=dict(slab,All="All months")
for k in ["El Nino","non El Nino"]:
	d=A[A.stratum==k].sort_values("lead_month")
	axb.plot(d.lead_month,d.anom_corr,color=scol[k],lw=1.4,marker="o",ms=2.5,label=slab[k])
	axb.plot(d.lead_month,d.pers_anom_corr,color=scol[k],lw=0.9,ls="--")
axb.plot([],[],color="0.4",lw=0.9,ls="--",label="Persistence")
axb.set_xticks(leads)
axb.set_xlabel("Forecast lead month")
axb.set_ylabel("Anomaly correlation (% cells DHW ≥ 4)")
axb.set_ylim(0,1.02)
axb.legend(frameon=False,loc="lower left")

def roc_panel(ax,series,ylabel,with_obs=True):
	"""series: list of (label, colour, clim AUC, obs (auc,lo,hi) or None, leads DataFrame with auc/lo/hi).
	Climatological reference as a dashed line; observed points offset slightly per series so they do not overlap."""
	n=len(series)
	for j,(lab,col,clim,obs,d) in enumerate(series):
		dx=(j-(n-1)/2)*0.12
		ax.axhline(clim,color=col,lw=0.8,ls="--",zorder=0)
		if obs is not None:
			ax.errorbar([xo+dx],[obs[0]],yerr=[[obs[0]-obs[1]],[obs[2]-obs[0]]],fmt="o",color=col,ms=3,elinewidth=0.9)
		ax.fill_between(leads,d.auc_lo,d.auc_hi,color=col,alpha=0.1,lw=0)
		ax.plot(leads,d.auc,color=col,lw=1.3,marker="o",ms=2.5,label=lab)
	ax.axhline(0.5,color="0.6",lw=0.6,ls=":")
	if with_obs:
		ax.axvline(0.2,color="0.85",lw=0.6)
		ax.set_xticks([xo]+list(leads))
		ax.set_xticklabels(["Obs."]+[str(l) for l in leads])
		ax.set_xlim(xo-0.6,7.4)
	else:
		ax.set_xticks(leads)
		ax.set_xlim(0.6,7.4)
	ax.set_xlabel("Forecast lead month")
	ax.set_ylabel(ylabel)

#### c: DHW ROC area pooled (all / El Nino / non-El Nino, as d) ####
def dhw_series(strata,col,lab):
	series=[]
	for k in strata:
		f=Rd[(Rd.source=="fc")&(Rd.stratum==k)].sort_values("lead_month")
		c=Rd[(Rd.source=="clim")&(Rd.stratum==k)&(Rd.lead_month==1)].iloc[0]
		series.append((lab[k],col[k],c.auc,None,f))
	return series
roc_panel(axc,dhw_series(["All","El Nino","non-El Nino"],scol,slab_c),"ROC area (DHW ≥ 4)",with_obs=False)
axc.set_ylim(0.86,1.0)
axc.plot([],[],color="0.4",lw=0.8,ls="--",label="Climatology")
axc.legend(frameon=False,loc="upper right")

#### d: bleaching ROC area pooled ####
series=[]
for k in ["All","El Nino","non-El Nino"]:
	d=Bp[Bp.stratum==k].set_index("lead")
	series.append((slab[k],scol[k],d.loc[-1,"auc"],tuple(d.loc[0,["auc","auc_lo","auc_hi"]]),d.loc[1:7]))
roc_panel(axd,series,"ROC area (bleaching ≥ 10%)")
axd.set_ylim(0.48,0.83)
axd.legend(frameon=False,loc="upper center",ncol=3,bbox_to_anchor=(0.55,1.02))

#### e: bleaching ROC area per region ####
regions=["Caribbean","East_Africa","Coral_Triangle_S","Coral_Triangle_NE","GBR","SW_Pacific"]
rlab={"Caribbean":"Caribbean","East_Africa":"East Africa","Coral_Triangle_S":"S. Coral Triangle",
	"Coral_Triangle_NE":"N. & E. Coral Triangle","GBR":"Great Barrier Reef","SW_Pacific":"SW Pacific"}
rcol=dict(zip(regions,["#2a78d6","#1baf7a","#eb6834","#eda100","#e87ba4","#6250d6"]))
series=[]
for k in regions:
	d=Br[Br.region==k].set_index("lead")
	series.append((rlab[k],rcol[k],d.loc[-1,"auc"],tuple(d.loc[0,["auc","auc_lo","auc_hi"]]),d.loc[1:7]))
roc_panel(axe,series,"ROC area (bleaching ≥ 10%)")
axe.set_ylim(0.3,1.0)
axe.legend(frameon=False,loc="upper center",ncol=3,fontsize=6,columnspacing=0.8,handlelength=1.5,bbox_to_anchor=(0.55,1.02))

for ax in [axb,axc,axd,axe]:
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
axa.spines[["top","right"]].set_visible(False)
axa.grid(axis="y",color="0.92",lw=0.5)
for i,ax in enumerate([axa,axb,axc,axd,axe]):
	ax.text(-0.02 if i>0 else -0.01,1.04,"abcde"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.savefig("figs/skill_overview" + suffix + ".png",dpi=300)
print("Saved figs/skill_overview" + suffix + ".png")
if suffix:
	sys.exit()

#SI: DHW ROC area per El Nino event
ecol={"El Nino 1997/98":"#2a78d6","El Nino 2009/10":"#6250d6","El Nino 2015/16":"#eb6834","El Nino 2023/24":"#e87ba4","non-El Nino":"0.5"}
elab={k:k.replace("El Nino ","") for k in ecol}
elab["non-El Nino"]="Non-El Niño"
fig,ax=plt.subplots(figsize=(WIDTH/2,2.6))
roc_panel(ax,dhw_series(list(ecol),ecol,elab),"ROC area (DHW ≥ 4)",with_obs=False)
ax.set_ylim(0.84,1.0)
ax.legend(frameon=False,loc="lower left",ncol=3)
ax.spines[["top","right"]].set_visible(False)
ax.grid(axis="y",color="0.92",lw=0.5)
fig.tight_layout()
fig.savefig("figs/dhw_roc_events.png",dpi=300)
print("Saved figs/dhw_roc_events.png")
