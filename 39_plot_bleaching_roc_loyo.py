import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skillplots import leads,roc_panel,region_roc_series,regions,rcol
apply_figstyle()

#SI: leave-one-year-out cross-validation of the bleaching ROC area (Fig. 1 d, e; 31_bleaching_roc_pooled.py loyo,
#slopes from 37_loyo_impact_model.R): each survey scored with the global impact model refitted without its year.
# a: pooled, all / El Nino / non-El Nino survey months; b: per region, all years pooled within each region.
#Solid = LOYO (95% intervals from resampling sites); thin dashed (tick at "Obs.") = in-sample (Fig. 1 d, e);
#long-dashed horizontal = climatological reference (LOYO); "Obs." = observed DHW.

Bp,Bpi=[pd.read_csv("model_outputs/bleaching_roc_pooled" + s + ".csv") for s in ["_loyo",""]]
Br,Bri=[pd.read_csv("model_outputs/bleaching_roc_by_region" + s + ".csv") for s in ["_loyo",""]]
scol={"El Nino":"#eb6834","non-El Nino":"#1baf7a","All":"k"}
slab={"El Nino":"El Niño","non-El Nino":"Non-El Niño","All":"All surveys"}

fig,(axa,axb)=plt.subplots(1,2,figsize=(WIDTH,2.6))
fig.subplots_adjust(left=0.07,right=0.98,top=0.84,bottom=0.16,wspace=0.25)

def insample(ax,d,col,dx):
	"""In-sample result: thin dashed line over leads, short horizontal tick at the observed-DHW position."""
	ax.plot(leads,d.loc[1:7,"auc"],color=col,lw=0.7,ls=(0,(2,1.5)),zorder=4)
	ax.plot([-0.6+dx],[d.loc[0,"auc"]],marker="_",color=col,ms=6,mew=0.8,zorder=4)

#### a: pooled ####
series=[]
for j,k in enumerate(["All","El Nino","non-El Nino"]):
	d=Bp[Bp.stratum==k].set_index("lead")
	series.append((slab[k],scol[k],d.loc[-1,"auc"],tuple(d.loc[0,["auc","auc_lo","auc_hi"]]),d.loc[1:7]))
roc_panel(axa,series,"ROC area (bleaching ≥ 10%)")
for j,k in enumerate(["All","El Nino","non-El Nino"]):
	insample(axa,Bpi[Bpi.stratum==k].set_index("lead"),scol[k],(j-1)*0.12)
axa.set_ylim(0.48,0.83)

#### b: per region ####
roc_panel(axb,region_roc_series(Br),"ROC area (bleaching ≥ 10%)")
for j,k in enumerate(regions):
	insample(axb,Bri[Bri.region==k].set_index("lead"),rcol[k],(j-(len(regions)-1)/2)*0.12)
axb.set_ylim(0.3,1.0)

#Legends: series, then line styles
for ax,kw in [(axa,dict(ncol=3,bbox_to_anchor=(0.55,1.1))),
		(axb,dict(ncol=3,fontsize=6,columnspacing=0.8,handlelength=1.5,bbox_to_anchor=(0.55,1.12)))]:
	ax.legend(frameon=False,loc="upper center",**kw)
axa.add_artist(axa.get_legend())
h=[axa.plot([],[],color="0.3",lw=1.3,label="LOYO")[0],axa.plot([],[],color="0.3",lw=0.7,ls=(0,(2,1.5)),label="In-sample")[0],
	axa.plot([],[],color="0.3",lw=0.8,ls="--",label="Climatology")[0]]
axa.legend(handles=h,frameon=False,loc="lower right",ncol=3,handlelength=1.8)

for i,ax in enumerate([axa,axb]):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.06,1.12,"ab"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.savefig("figs/hindcast_validation/bleaching_roc_loyo.png",dpi=300)
print("Saved figs/hindcast_validation/bleaching_roc_loyo.png")
