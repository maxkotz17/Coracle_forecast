import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figstyle()
import os

#Regional vs global DHW-bleaching impact models, in the style of Coracle Fig. 1b:
# a: all regional linear FE estimates and the global model at 13 deg (median |lat| of the sample)
# b-f: each regional estimate vs the global model at that region's mean |lat|. Shading: 95% CIs (Conley 200km)
#Rugs: observed DHW of all surveys (black, every panel) and of the region's surveys (region colour, b-f); DHW > 8 at 8
#Run locally (bleaching panel data in the Coracle workspace), after 07_regional_impact_models.R

coracle_dir=os.path.expanduser("~/Documents/projects/Coracle/")
mo="model_outputs/"

coefs=pd.read_csv(mo + "global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv(mo + "global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
comp=pd.read_csv(mo + "regional_comparison.csv")

#Observed DHW by region (as in 07)
DF=pd.read_csv(coracle_dir + "bleaching_data_final/Final_Panel_Data_allDHW_01July.csv",low_memory=False)
DF=DF[DF.dhw.notna()&DF.Percent_Bleached.notna()&DF.Ecoregion_Name.notna()&DF.Date_Month.notna()]
region_map=pd.read_csv(mo + "region_map.csv")
DF=DF.merge(region_map,how="left",on=["Ecoregion_Name","Realm_Name"])

def global_slope(lat):
	g=np.array([1,lat])
	return g@coefs.values,np.sqrt(g@vcov@g)

order=["Caribbean","Coral_Triangle","East_Africa","GBR","SW_Pacific"]
labels={"Caribbean":"Caribbean","Coral_Triangle":"Coral Triangle","East_Africa":"East Africa",
	"GBR":"Great Barrier Reef","SW_Pacific":"SW Pacific"}
colors={"Caribbean":"#2a78d6","Coral_Triangle":"#eb6834","East_Africa":"#1baf7a","GBR":"#e87ba4","SW_Pacific":"#6250d6"}
x=np.linspace(0,8,50)
z=1.96

def rug(ax,d,y,color,alpha):
	ax.plot(d.clip(upper=8),np.full(len(d),y),"|",color=color,ms=4,alpha=alpha,mew=0.6)

def plot_impact_curves(grid):
	"""Draw the overview (a) and five regional panels (b-f) on a 2 x 3 array of axes (also used by 34)."""
	ax0=grid[0,0]
	axs=list(grid.ravel()[1:])

	#a: overview
	b13,se13=global_slope(13)
	ax0.fill_between(x,(b13-z*se13)*x,(b13+z*se13)*x,color="0.85",lw=0)
	ax0.plot(x,b13*x,color="k",lw=2,label="Global, 13°")
	for reg in order:
		r=comp.set_index("region").loc[reg]
		ax0.plot(x,r.regional_slope*x,color=colors[reg],lw=1.5,ls="--",label=labels[reg])
	rug(ax0,DF.dhw,-1.8,"k",0.05)
	ax0.legend(fontsize=7,frameon=False,loc="upper left")
	ax0.set_ylabel("Coral bleaching (%)",fontsize=7)

	#b-f: per region
	for ax,reg in zip(axs,order):
		r=comp.set_index("region").loc[reg]
		bg,seg=global_slope(r.mean_abs_lat)
		ax.fill_between(x,(bg-z*seg)*x,(bg+z*seg)*x,color="0.85",lw=0)
		ax.plot(x,bg*x,color="k",lw=1.5,label="Global, " + str(int(round(r.mean_abs_lat))) + "°")
		ax.fill_between(x,(r.regional_slope-z*r.regional_se)*x,(r.regional_slope+z*r.regional_se)*x,
			color=colors[reg],alpha=0.2,lw=0)
		ax.plot(x,r.regional_slope*x,color=colors[reg],lw=1.5,ls="--",label=labels[reg])
		rug(ax,DF.dhw,-3,"k",0.05)
		rug(ax,DF.loc[DF.region==reg,"dhw"],-7,colors[reg],0.3)
		ax.legend(fontsize=7,frameon=False,loc="upper left")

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

if __name__=="__main__":
	#2 x 3 grid: overview (a) and five regions (b-f)
	fig,grid=plt.subplots(2,3,figsize=(WIDTH,4.4))
	plot_impact_curves(grid)
	fig.tight_layout()
	os.makedirs("figs/Nino_forecast",exist_ok=True)
	fig.savefig("figs/Nino_forecast/impact_curves_regional.png",dpi=300)
	print("Saved figs/Nino_forecast/impact_curves_regional.png")
