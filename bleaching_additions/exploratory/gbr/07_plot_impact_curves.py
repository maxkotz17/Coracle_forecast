import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

#Version of figs/impact_curves_regional.png (10_plot_impact_curves.py) with the impact models re-estimated on the
#Coracle panel plus the new GBR surveys (06_impact_models_additions.R):
# a: regional estimates and the global model at 13 deg; b-f: each regional estimate vs the global model at the region's
#    mean |lat|, shading 95% CIs (Conley 200 km; GBR regional model clustered by survey year, see 06)
# thin dotted lines: the same estimates from the Coracle panel only (= the original figure)
# rugs: observed DHW of all surveys of the variant (black, every panel) and of the region's surveys (region colour, b-f)
#Usage (from inside bleaching_additions/exploratory/gbr/): python 07_plot_impact_curves.py [plus_transect | plus_transect_rhis | plus_transect_rhis_aerial]
#Output: figs/impact_curves_regional_<variant>.png

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"../../..")
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()

variant=sys.argv[1] if len(sys.argv)>1 else "plus_transect"
mo="data/model_outputs/"

def load(v):
	coefs=pd.read_csv(mo + v + "/global_linear_lat_coefs.csv",index_col=0).x
	vcov=pd.read_csv(mo + v + "/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
	comp=pd.read_csv(mo + v + "/regional_comparison.csv").set_index("region")
	return coefs,vcov,comp
coefs,vcov,comp=load(variant)
coefs0,vcov0,comp0=load("coracle")
DF=pd.read_csv(mo + variant + "/panel.csv")

def global_slope(lat,c=coefs,v=vcov):
	g=np.array([1,lat])
	return g@c.values,np.sqrt(g@v@g)

order=["Caribbean","Coral_Triangle","East_Africa","GBR","SW_Pacific"]
labels={"Caribbean":"Caribbean","Coral_Triangle":"Coral Triangle","East_Africa":"East Africa",
	"GBR":"Great Barrier Reef","SW_Pacific":"SW Pacific"}
colors={"Caribbean":"#2a78d6","Coral_Triangle":"#eb6834","East_Africa":"#1baf7a","GBR":"#e87ba4","SW_Pacific":"#6250d6"}
vlab={"plus_transect":"+ GBR transects","plus_transect_rhis":"+ GBR transects and RHIS",
	"plus_transect_rhis_aerial":"+ GBR transects, RHIS and aerial surveys"}[variant]
x=np.linspace(0,8,50)
z=1.96

fig,grid=plt.subplots(2,3,figsize=(WIDTH,4.4))
ax0=grid[0,0]
axs=list(grid.ravel()[1:])
b13,se13=global_slope(13)
ax0.fill_between(x,(b13-z*se13)*x,(b13+z*se13)*x,color="0.85",lw=0)
ax0.plot(x,b13*x,color="k",lw=2,label="Global, 13°")
ax0.plot(x,global_slope(13,coefs0,vcov0)[0]*x,color="k",lw=0.8,ls=":")
for reg in order:
	ax0.plot(x,comp.loc[reg,"regional_slope"]*x,color=colors[reg],lw=1.5,ls="--",label=labels[reg])
ax0.plot(DF.DHW.clip(upper=8),np.full(len(DF),-1.8),"|",color="k",ms=4,alpha=0.05,mew=0.6)
ax0.legend(fontsize=7,frameon=False,loc="upper left")
ax0.set_ylabel("Coral bleaching (%)",fontsize=7)

for ax,reg in zip(axs,order):
	r=comp.loc[reg]
	r0=comp0.loc[reg]
	bg,seg=global_slope(r.mean_abs_lat)
	ax.fill_between(x,(bg-z*seg)*x,(bg+z*seg)*x,color="0.85",lw=0)
	ax.plot(x,bg*x,color="k",lw=1.5,label="Global, " + str(int(round(r.mean_abs_lat))) + "°")
	ax.fill_between(x,(r.regional_slope-z*r.regional_se)*x,(r.regional_slope+z*r.regional_se)*x,color=colors[reg],alpha=0.2,lw=0)
	ax.plot(x,r.regional_slope*x,color=colors[reg],lw=1.5,ls="--",label=labels[reg] + " (n = " + str(int(r.n_used)) + ")")
	changed=abs(r.regional_slope-r0.regional_slope)>1e-9
	if changed:
		ax.plot(x,r0.regional_slope*x,color=colors[reg],lw=0.8,ls=":",label="Coracle only (n = " + str(int(r0.n_used)) + ")")
		ax.plot(x,global_slope(r0.mean_abs_lat,coefs0,vcov0)[0]*x,color="k",lw=0.8,ls=":")
	ax.plot(DF.DHW.clip(upper=8),np.full(len(DF),-3),"|",color="k",ms=4,alpha=0.05,mew=0.6)
	d=DF.DHW[DF.region==reg]
	ax.plot(d.clip(upper=8),np.full(len(d),-7),"|",color=colors[reg],ms=4,alpha=0.3,mew=0.6)
	ax.legend(fontsize=6.5,frameon=False,loc="upper left")

for i,ax in enumerate([ax0]+axs):
	ax.set_xlim(0,8)
	ax.set_ylim((-3,32) if ax is ax0 else (-9,60))
	ax.axhline(0,color="0.6",lw=0.5)
	ax.spines[["top","right"]].set_visible(False)
	ax.tick_params(labelsize=7)
	ax.text(-0.02,1.02,"abcdef"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER)
	if ax in grid[1]:
		ax.set_xlabel("Degree heating weeks (°C-weeks)",fontsize=7)
grid[1,0].set_ylabel("Coral bleaching (%)",fontsize=7)
fig.suptitle("Coracle panel " + vlab,fontsize=7)
fig.tight_layout()
os.makedirs("figs",exist_ok=True)
out="figs/impact_curves_regional_" + variant + ".png"
fig.savefig(out,dpi=300)
print("Saved " + out)
