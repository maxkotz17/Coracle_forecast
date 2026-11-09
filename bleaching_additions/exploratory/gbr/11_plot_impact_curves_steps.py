import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

#Impact curves (style of figs/Nino_forecast/impact_curves_regional.png) showing the effect of each data addition
#(06_impact_models_additions.R): Coracle baseline (dotted), + GBR transects and RHIS (dashed), + GBR aerial surveys
#(solid). a: global model at 13 deg; b-f: regional estimate (region colour) and global model at the region's mean |lat|
#(black), shading = 95% CIs of the final step (global: Conley 200 km; regional: Conley 200 km, GBR clustered by year).
#Rugs: observed DHW of all surveys (black) and of the region's surveys (colour) in the final step.
#Output: figs/impact_curves_regional_steps.png. Run from inside bleaching_additions/exploratory/gbr/ after 06.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"../../..")
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()

mo="data/model_outputs/"
steps=[("coracle","Coracle",":"),("plus_transect_rhis","+ GBR transects and RHIS","--"),("plus_transect_rhis_aerial","+ GBR aerial surveys","-")]
def load(v):
	coefs=pd.read_csv(mo + v + "/global_linear_lat_coefs.csv",index_col=0).x
	vcov=pd.read_csv(mo + v + "/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
	return coefs,vcov,pd.read_csv(mo + v + "/regional_comparison.csv").set_index("region")
M={v:load(v) for v,_,_ in steps}
final=steps[-1][0]
DF=pd.read_csv(mo + final + "/panel.csv")

def gslope(v,lat):
	c,V,_=M[v]
	g=np.array([1,lat])
	return g@c.values,np.sqrt(g@V@g)

order=["Caribbean","Coral_Triangle","East_Africa","GBR","SW_Pacific"]
labels={"Caribbean":"Caribbean","Coral_Triangle":"Coral Triangle","East_Africa":"East Africa","GBR":"Great Barrier Reef","SW_Pacific":"SW Pacific"}
colors={"Caribbean":"#2a78d6","Coral_Triangle":"#eb6834","East_Africa":"#1baf7a","GBR":"#e87ba4","SW_Pacific":"#6250d6"}
x=np.linspace(0,8,50)
z=1.96

fig,grid=plt.subplots(2,3,figsize=(WIDTH,4.6))
ax0=grid[0,0]
b,se=gslope(final,13)
ax0.fill_between(x,(b-z*se)*x,(b+z*se)*x,color="0.88",lw=0)
for v,lab,ls in steps:
	ax0.plot(x,gslope(v,13)[0]*x,color="k",lw=1.4,ls=ls)
ax0.plot(DF.DHW.clip(upper=8),np.full(len(DF),-1.8),"|",color="k",ms=4,alpha=0.05,mew=0.6)
ax0.text(0.03,0.95,"Global, 13°",transform=ax0.transAxes,fontsize=7,va="top")
ax0.set_ylabel("Coral bleaching (%)",fontsize=7)
for ax,reg in zip(grid.ravel()[1:],order):
	rf=M[final][2].loc[reg]
	bg,sg=gslope(final,rf.mean_abs_lat)
	ax.fill_between(x,(bg-z*sg)*x,(bg+z*sg)*x,color="0.88",lw=0)
	ax.fill_between(x,(rf.regional_slope-z*rf.regional_se)*x,(rf.regional_slope+z*rf.regional_se)*x,color=colors[reg],alpha=0.18,lw=0)
	for v,lab,ls in steps:
		r=M[v][2].loc[reg]
		ax.plot(x,gslope(v,r.mean_abs_lat)[0]*x,color="k",lw=1.1,ls=ls)
		ax.plot(x,r.regional_slope*x,color=colors[reg],lw=1.5,ls=ls)
	ax.plot(DF.DHW.clip(upper=8),np.full(len(DF),-3),"|",color="k",ms=4,alpha=0.05,mew=0.6)
	d=DF.DHW[DF.region==reg]
	ax.plot(d.clip(upper=8),np.full(len(d),-7),"|",color=colors[reg],ms=4,alpha=0.3,mew=0.6)
	ax.text(0.03,0.95,labels[reg] + " (" + str(int(round(rf.mean_abs_lat))) + "°)",transform=ax.transAxes,fontsize=7,va="top",color=colors[reg])
for i,ax in enumerate(grid.ravel()):
	ax.set_xlim(0,8)
	ax.set_ylim((-3,40) if i==0 else (-9,60))
	ax.axhline(0,color="0.6",lw=0.5)
	ax.spines[["top","right"]].set_visible(False)
	ax.tick_params(labelsize=7)
	ax.text(-0.02,1.02,"abcdef"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER)
	if ax in grid[1]:
		ax.set_xlabel("Degree heating weeks (°C-weeks)",fontsize=7)
grid[1,0].set_ylabel("Coral bleaching (%)",fontsize=7)
h=[Line2D([],[],color="0.3",lw=1.4,ls=ls) for _,_,ls in steps]+[Line2D([],[],color="k",lw=1.2),Line2D([],[],color="#e87ba4",lw=1.5)]
l=[lab for _,lab,_ in steps]+["Global model","Regional model"]
fig.legend(h,l,loc="upper center",ncol=5,frameon=False,fontsize=7)
fig.tight_layout(rect=(0,0,1,0.95))
os.makedirs("figs",exist_ok=True)
fig.savefig("figs/impact_curves_regional_steps.png",dpi=300)
print("Saved figs/impact_curves_regional_steps.png")
for v,lab,_ in steps:
	r=M[v][2].loc["GBR"]
	print(f"{lab:28s} global 13 deg {gslope(v,13)[0]:.2f}  GBR regional {r.regional_slope:.2f} +- {r.regional_se:.2f} (n={int(r.n_used)})  global at GBR lat {gslope(v,r.mean_abs_lat)[0]:.2f}")
