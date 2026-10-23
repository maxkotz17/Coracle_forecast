import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figstyle()

#Heat-explained bleaching with observed vs forecast DHW (27_bleaching_r2.R), global impact model refitted
#on the impact-model panel with the same fixed effects:
# a: within R2 (95% interval from resampling years)
# b: DHW coefficient at the median |lat| (95% interval from Conley 200 km standard errors)
#x-axis: observed CoralTemp DHW at the forecast location, then forecast DHW (ensemble mean) by lead month

R=pd.read_csv("model_outputs/bleaching_r2_forecast.csv").set_index("dhw")
order=["obs_cell"] + ["lead" + str(l) for l in range(1,8)]
R=R.loc[order]
#Gap between the observed benchmark and the forecast leads
x=np.array([-0.6]+list(range(1,8)),dtype=float)
labels=["Observed"] + [str(l) for l in range(1,8)]
col=["k"] + ["tab:red"]*7

fig,axs=plt.subplots(1,2,figsize=(WIDTH*0.66,2.4))
for i,(ax,(m,lo,hi,ylabel)) in enumerate(zip(axs,[("r2_within","r2_within_lo","r2_within_hi","Within R²"),
		("slope_med_lat","slope_conley_lo","slope_conley_hi","DHW coefficient (% per °C-week)")])):
	ax.errorbar(x,R[m],yerr=[R[m]-R[lo],R[hi]-R[m]],fmt="none",ecolor=col,elinewidth=1.2,capsize=0)
	ax.scatter(x,R[m],c=col,s=14,zorder=3)
	#Observed value as a reference line across the forecast leads
	ax.axhline(R.loc["obs_cell",m],color="0.6",lw=0.6,ls="--",zorder=0)
	ax.axvline(0.2,color="0.85",lw=0.6)
	ax.set_xticks(x)
	ax.set_xticklabels(labels)
	ax.set_xlabel("Forecast lead month")
	ax.set_ylabel(ylabel)
	ax.set_ylim(bottom=0)
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.02,1.04,"ab"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.tight_layout()
fig.savefig("figs/bleaching_r2_forecast.png",dpi=300)
print("Saved figs/bleaching_r2_forecast.png")
