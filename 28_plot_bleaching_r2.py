import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
apply_figstyle()

#Bleaching validation of the forecasts, observed CoralTemp DHW (left) vs forecast DHW by lead month:
# a: within R2 of the global impact model refitted on the impact-model panel (27_bleaching_r2.R; 95% interval
#    from resampling years)
# b: DHW coefficient at the median |lat| (95% interval from Conley 200 km standard errors)
# c: ROC area of predicted heat-driven bleaching for surveys with >= 10% bleaching, all population-level
#    surveys, all / El Nino windows / non-El Nino (31_bleaching_roc_pooled.py; 95% interval from resampling sites)

R=pd.read_csv("model_outputs/bleaching_r2_forecast.csv").set_index("dhw")
order=["obs_cell"] + ["lead" + str(l) for l in range(1,8)]
R=R.loc[order]
C=pd.read_csv("model_outputs/bleaching_roc_pooled.csv")
#Gap between the observed benchmark and the forecast leads
xpos=np.array([-0.6]+list(range(1,8)),dtype=float)
labels=["Observed"] + [str(l) for l in range(1,8)]

fig,axs=plt.subplots(1,3,figsize=(WIDTH,2.5))
col=["k"] + ["tab:red"]*7
for i,(m,lo,hi,ylabel) in enumerate([("r2_within","r2_within_lo","r2_within_hi","Within R²"),
		("slope_med_lat","slope_conley_lo","slope_conley_hi","DHW coefficient (% per °C-week)")]):
	ax=axs[i]
	ax.errorbar(xpos,R[m],yerr=[R[m]-R[lo],R[hi]-R[m]],fmt="none",ecolor=col,elinewidth=1.2,capsize=0)
	ax.scatter(xpos,R[m],c=col,s=14,zorder=3)
	#Observed value as a reference line across the forecast leads
	ax.axhline(R.loc["obs_cell",m],color="0.6",lw=0.6,ls="--",zorder=0)
	ax.set_ylabel(ylabel)
	ax.set_ylim(bottom=0)

#c: pooled ROC area by stratum
ax=axs[2]
scol={"All":"k","El Nino":"#eb6834","non-El Nino":"#1baf7a"}
slab={"All":"All surveys","El Nino":"El Niño","non-El Nino":"Non-El Niño"}
for k,dx in [("All",0),("El Nino",-0.12),("non-El Nino",0.12)]:
	d=C[C.stratum==k].sort_values("lead")
	x=xpos+dx
	ax.fill_between(x[1:],d.auc_lo.values[1:],d.auc_hi.values[1:],color=scol[k],alpha=0.12,lw=0)
	ax.plot(x[1:],d.auc.values[1:],color=scol[k],lw=1.3,marker="o",ms=2.5,label=slab[k])
	ax.errorbar(x[0],d.auc.values[0],yerr=[[d.auc.values[0]-d.auc_lo.values[0]],[d.auc_hi.values[0]-d.auc.values[0]]],
		fmt="o",color=scol[k],ms=3.5,elinewidth=1.2,capsize=0)
ax.axhline(0.5,color="0.6",lw=0.6,ls="--",zorder=0)
ax.set_ylim(0.45,0.85)
ax.set_ylabel("ROC area (bleaching ≥ 10%)")
ax.legend(frameon=False,loc="lower right")

for i,ax in enumerate(axs):
	ax.axvline(0.2,color="0.85",lw=0.6)
	ax.set_xticks(xpos)
	ax.set_xticklabels(labels)
	ax.set_xlabel("Forecast lead month")
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.02,1.04,"abc"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.tight_layout()
fig.savefig("figs/bleaching_r2_forecast.png",dpi=300)
print("Saved figs/bleaching_r2_forecast.png")
