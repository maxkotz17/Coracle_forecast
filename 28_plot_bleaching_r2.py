import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figstyle()

#Share of the heat-explained variation in bleaching recovered by forecast DHW (27_bleaching_r2.R):
# a: within R2 with forecast DHW relative to observed DHW, by lead (refit and fixed Coracle coefficients)
# b: DHW sensitivity of bleaching (refit, median |lat|) relative to observed DHW
#Shading: 95% intervals from resampling years

R=pd.read_csv("model_outputs/bleaching_r2_forecast.csv")
L=R[R.dhw.str.startswith("lead")].copy()
L["lead"]=L.dhw.str.replace("lead","").astype(int)

fig,axs=plt.subplots(1,2,figsize=(WIDTH*0.66,2.4))
ax=axs[0]
for c,lab,col,ls in [("ratio_refit","Refitted","tab:red","-"),("ratio_fixed","Coracle coefficients","0.35","--")]:
	ax.plot(L.lead,L[c],color=col,ls=ls,marker="o",ms=3,lw=1.5,label=lab)
	ax.fill_between(L.lead,L[c + "_lo"],L[c + "_hi"],color=col,alpha=0.12,lw=0)
ax.set_ylabel("Within R² relative to observed DHW")
ax.legend(frameon=False,loc="upper right")
ax=axs[1]
ax.plot(L.lead,L.slope_ratio,color="tab:red",marker="o",ms=3,lw=1.5)
ax.set_ylabel("DHW sensitivity relative to observed DHW")
for i,ax in enumerate(axs):
	ax.axhline(1,color="0.6",lw=0.6)
	ax.set_xticks(range(1,8))
	ax.set_xlabel("Lead month")
	ax.set_ylim(-0.5 if i==0 else 0,2.6 if i==0 else 1.5)
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.02,1.04,"ab"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.tight_layout()
fig.savefig("figs/bleaching_r2_forecast.png",dpi=300)
print("Saved figs/bleaching_r2_forecast.png")
