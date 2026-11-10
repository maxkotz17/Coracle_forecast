import sys
from coracle_utils import LATEST_INIT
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
apply_figstyle()

#Simplified forecast maps (user 2026-11-05), 2 x 2, DHW left | bleaching right, all forecast locations (19's pixel_metrics)
#binned to 0.25 deg (medians, as 12):
# a peak DHW (ensemble median; 19 peak_DHW = maximum over the forecast of the member-median monthly DHW)
# b peak heat-driven bleaching (19 peak_bleach = impact model (central parameters) of that peak DHW)
# c probability of DHW >= 4 (fraction of members reaching it in the stats window, lead months 2-7; 19 P_DHW4_fact)
# d probability of heat-driven bleaching >= 30% (fraction of the 1000 realisations, window as c; 19 P_Bleaching30_fact)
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

proj=ccrs.EqualEarth(central_longitude=180)
data_crs=ccrs.PlateCarree()
def base_map(ax):
	"""Coracle map convention (as 12): Equal Earth centred on 180, light grey land, cropped 40S-40N with an outline."""
	ax.set_global()
	ax.spines["geo"].set_visible(False)
	ax.add_feature(cfeature.LAND,facecolor="0.88",edgecolor="none",zorder=1)
	ax.add_feature(cfeature.COASTLINE,linewidth=0.3,zorder=1)
	ax.set_ylim(proj.transform_point(0,-40,data_crs)[1],proj.transform_point(0,40,data_crs)[1])
	lat=np.linspace(-40,40,200)
	lon=np.linspace(-179.999,179.999,400)
	xs=np.concatenate([lon,np.full(lat.size,179.999),lon[::-1],np.full(lat.size,-179.999)])
	ys=np.concatenate([np.full(lon.size,-40),lat,np.full(lon.size,40),lat[::-1]])
	pts=proj.transform_points(ccrs.PlateCarree(central_longitude=180),xs,ys)
	ax.plot(pts[:,0],pts[:,1],color="k",lw=0.6,zorder=10,clip_on=False)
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
	ax.text(0.0,1.03,"abcd"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER)
scatter(axs[0,0],D,"peak_DHW",dhw_cmap,dhw_norm)
colorbar_h(fig,axs[0,0],dhw_cmap,dhw_norm,"Peak DHW (°C-weeks), ensemble median",dhw_bounds)
scatter(axs[0,1],D,"peak_bleach",bl_cmap,bl_norm)
colorbar_h(fig,axs[0,1],bl_cmap,bl_norm,"Peak heat-driven bleaching (%), ensemble median",bl_bounds)
scatter(axs[1,0],D,"P_DHW4_fact",p_cmap,p_norm)
colorbar_h(fig,axs[1,0],p_cmap,p_norm,"Probability of DHW ≥ 4 °C-weeks",p_bounds)
scatter(axs[1,1],D,"P_Bleaching30_fact",p_cmap,p_norm)
colorbar_h(fig,axs[1,1],p_cmap,p_norm,"Probability of heat-driven bleaching ≥ 30%",p_bounds)
fn=FIGDIR + "maps_simple_pixels_" + tag + ".png"
fig.savefig(fn,dpi=300)
print("Saved",fn)
