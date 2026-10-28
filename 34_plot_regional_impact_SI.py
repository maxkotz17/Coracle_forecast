import importlib
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skillplots import roc_panel,region_roc_series,r2_panels
apply_figstyle()

#SI figure on the regional impact models:
# a-f: regional vs global DHW-bleaching impact models (10_plot_impact_curves.py)
# g, h: within R² and DHW coefficient of the global impact model refitted with observed or forecast DHW by lead
#    (27_bleaching_r2.R, as 28 a, b)
# i: ROC area of bleaching >= 10% within each region, using the regional impact models (MEOW regions; both Coral
#    Triangle parts use the Coral Triangle model) (31_bleaching_roc_pooled.py regional, as 33 e)
#Run locally

impact_curves=importlib.import_module("10_plot_impact_curves")
Br=pd.read_csv("model_outputs/bleaching_roc_by_region_regional.csv")

fig,axs=plt.subplots(3,3,figsize=(WIDTH,6.9))
impact_curves.plot_impact_curves(axs[:2])
r2_panels(axs[2,:2])
roc_panel(axs[2,2],region_roc_series(Br),"ROC area (bleaching ≥ 10%)")
axs[2,2].set_ylim(0.3,1.08)
axs[2,2].legend(frameon=False,loc="upper center",ncol=2,fontsize=5.5,columnspacing=0.8,handlelength=1.5,
	bbox_to_anchor=(0.62,1.04))
for i,ax in enumerate(axs[2]):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.02,1.02,"ghi"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER)
fig.tight_layout()
fig.savefig("figs/hindcast_validation/regional_impact_SI.png",dpi=300)
print("Saved figs/hindcast_validation/regional_impact_SI.png")
