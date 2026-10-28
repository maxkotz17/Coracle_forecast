import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figstyle()

#Bleaching case studies (29_bleaching_case_studies.py): ROC area, hit rate and false alarm ratio for
#surveys with >= 10% bleaching, using the impact model with observed DHW ("Observed") and forecast DHW
#issued 1-7 months earlier. One line per case study.

R=pd.read_csv("model_outputs/bleaching_case_studies.csv")
cases=list(dict.fromkeys(R.case))
colors=dict(zip(cases,["#2a78d6","#eb6834","#1baf7a","#e87ba4","#6250d6","#eda100","0.45","#008300"]))
x=lambda l: np.where(l==0,-0.6,l)

fig,axs=plt.subplots(1,3,figsize=(WIDTH,2.6))
for i,(ax,(m,ylabel)) in enumerate(zip(axs,[("auc","ROC area"),("hit_rate","Hit rate"),("false_alarm_ratio","False alarm ratio")])):
	for c in cases:
		d=R[R.case==c].sort_values("lead")
		if d[m].isna().all():
			continue
		ax.plot(x(d.lead[d.lead>0]),d[m][d.lead>0],color=colors[c],lw=1.2,marker="o",ms=2.5,label=c)
		ax.scatter(-0.6,d[m][d.lead==0],color=colors[c],s=12,zorder=3)
	if m=="auc":
		ax.axhline(0.5,color="0.6",lw=0.6,ls="--")
	ax.axvline(0.2,color="0.85",lw=0.6)
	ax.set_xticks([-0.6]+list(range(1,8)))
	ax.set_xticklabels(["Observed"]+[str(l) for l in range(1,8)])
	ax.set_xlabel("Forecast lead month")
	ax.set_ylabel(ylabel)
	ax.set_ylim(0 if m!="auc" else 0.4,1.02)
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.02,1.04,"abc"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h,l=axs[1].get_legend_handles_labels()
fig.legend(h,l,loc="lower center",ncol=4,frameon=False,bbox_to_anchor=(0.5,0))
fig.tight_layout(rect=(0,0.13,1,1))
fig.savefig("figs/hindcast_validation/bleaching_case_studies.png",dpi=300)
print("Saved figs/hindcast_validation/bleaching_case_studies.png")
