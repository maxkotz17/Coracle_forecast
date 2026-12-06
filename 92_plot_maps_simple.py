import sys
from coracle_utils import LATEST_INIT,FORECAST_PROVINCES,SEVERE_PROVINCES
import os
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from matplotlib.lines import Line2D
apply_figstyle()

#Simplified forecast maps (user 2026-11-05), 2 x 2, DHW left | bleaching right, all forecast locations (19's pixel_metrics)
#binned to 0.25 deg (medians, as 12):
# a peak DHW (ensemble median; 19 peak_DHW = maximum over the forecast of the member-median monthly DHW)
# b peak heat-driven bleaching (19 peak_bleach = impact model (central parameters) of that peak DHW)
# c probability of DHW >= 4 (fraction of members reaching it in the stats window, lead months 2-7; 19 P_DHW4_fact)
# d probability of heat-driven bleaching >= 30% (fraction of the 1000 realisations, window as c; 19 P_Bleaching30_fact)
#Locations: forecast cells with Coral/Algae (19, user 2026-12-06).
#Dark grey dots: reef locations of the provinces without a forecast (Red Sea & Arabia, Central Pacific, Tropical Eastern Pacific;
#user 2026-11-13); map centred on 160E (mapstyle.py).
#Colours as 12's maps_combined: peak DHW OrRd, peak bleaching RdPu, probabilities Blues (same scale for c and d).
#Usage: python 92_plot_maps_simple.py [tag, default <coracle_utils.LATEST_INIT>_dGMT2025_coraltemp] [spec, default v2_mixed]
#-> figs/Nino_forecast/<spec>/maps_simple_pixels_<tag>.png

tag=next((a for a in sys.argv[1:] if a.startswith("20")),LATEST_INIT + "_dGMT2025_coraltemp")
SPEC=next((a for a in sys.argv[1:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
FIGDIR="figs/Nino_forecast/" + SPEC + "/"
os.makedirs(FIGDIR,exist_ok=True)
P=pd.read_csv("data/pixel_metrics_" + tag + "_" + SPEC + ".csv")
res=0.25
P["lat"]=np.floor(P.lat/res)*res+res/2
P["lon"]=np.floor(P.lon/res)*res+res/2
D=P.groupby(["lat","lon"])[["peak_DHW","peak_bleach","P_DHW4_fact","P_Bleaching30_fact"]].median().reset_index()

from mapstyle import proj,data_crs,base_map,nonforecast_dots,NOFC_COLOR
def scatter(ax,df,col,cmap,norm):
	df=df[np.isfinite(df[col])].sort_values(col)
	ax.scatter(df.lon,df.lat,c=cmap(norm(df[col].values)),s=0.5,lw=0,transform=data_crs,zorder=2)
def colorbar_h(fig,ax,cmap,norm,label,ticks):
	cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=norm),ax=ax,orientation="horizontal",fraction=0.08,pad=0.03,aspect=30,shrink=0.8)
	cb.set_label(label)
	cb.set_ticks(ticks)

#Colour scales of 12
dhw_bounds=[0,1,2,4,6,8,12,16,20]
dhw_cmap=mcolors.ListedColormap(plt.get_cmap("OrRd")(np.linspace(0.15,1,len(dhw_bounds))))
dhw_norm=mcolors.BoundaryNorm(dhw_bounds+[30],dhw_cmap.N)
bl_bounds=[0,2,5,10,20,30,40,50]
bl_cmap=mcolors.ListedColormap(plt.get_cmap("RdPu")(np.linspace(0.15,1,len(bl_bounds))))
bl_norm=mcolors.BoundaryNorm(bl_bounds+[100],bl_cmap.N)
p_bounds=[0,0.2,0.4,0.6,0.8,1.0]
p_cmap=mcolors.ListedColormap(plt.get_cmap("Blues")(np.linspace(0.15,1,len(p_bounds)-1)))
p_norm=mcolors.BoundaryNorm(p_bounds,p_cmap.N)

fig,axs=plt.subplots(2,2,figsize=(WIDTH,3.7),subplot_kw={"projection":proj},layout="constrained")
for i,ax in enumerate(axs.ravel()):
	base_map(ax)
	nonforecast_dots(ax,provinces=SEVERE_PROVINCES if i==3 else FORECAST_PROVINCES)     #d: no severe-bleaching forecast in the NW Pacific (user 2026-12-06)
	ax.text(0.0,1.03,"abcd"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER)
scatter(axs[0,0],D,"peak_DHW",dhw_cmap,dhw_norm)
colorbar_h(fig,axs[0,0],dhw_cmap,dhw_norm,"Peak DHW (°C-weeks), ensemble median",dhw_bounds)
scatter(axs[0,1],D,"peak_bleach",bl_cmap,bl_norm)
colorbar_h(fig,axs[0,1],bl_cmap,bl_norm,"Peak heat-driven bleaching (%), ensemble median",bl_bounds)
scatter(axs[1,0],D,"P_DHW4_fact",p_cmap,p_norm)
colorbar_h(fig,axs[1,0],p_cmap,p_norm,"Probability of DHW ≥ 4 °C-weeks",p_bounds)
scatter(axs[1,1],D,"P_Bleaching30_fact",p_cmap,p_norm)
colorbar_h(fig,axs[1,1],p_cmap,p_norm,"Probability of heat-driven bleaching ≥ 30%",p_bounds)
fig.legend(handles=[Line2D([],[],marker="o",ls="",color=NOFC_COLOR,ms=2.5,label="Reefs without a forecast")],frameon=False,
	loc="lower center",bbox_to_anchor=(0.5,-0.075),handletextpad=0.2)
fn=FIGDIR + "maps_simple_pixels_" + tag + ".png"
fig.savefig(fn,dpi=300,bbox_inches="tight")
print("Saved",fn)
