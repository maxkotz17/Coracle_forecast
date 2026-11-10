import sys
from coracle_utils import LATEST_INIT
import importlib
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
import cartopy.crs as ccrs
import cartopy.feature as cfeature
apply_figstyle()

#Overview of the attribution component of the bleaching forecast (user 2026-11-05), one figure:
# a (top, full width) map of the fraction of attributable forecast risk (FAFR = 1 - P_cf / P_f) of heat-driven bleaching >= 30%
#   per location (19 FAFR_Bleaching30; P over the 1000 realisations in the stats window, lead months 2-7; computed where
#   P_f >= 0.1, grey where P_f < 0.1), 0.25 deg medians, Reds as the FAFR map of 12
# b % of reef locations whose peak heat-driven bleaching exceeds each level, forecast vs counterfactual forecast (20; 21's
#   exceedance_panel: median, 95% range, counterfactual 99th percentile)
# c of the locations with a forecast risk of at least 10% (P_f >= 0.1 over the realisations, the locations where FAFR is defined and
#   coloured in a; user 2026-11-05: a fixed share independent of the k / p50 products), the % with FAFR at or above each threshold, bleaching
#   >= 10% and >= 30% (21's fafr_panel; values at FAFR 0.5 and 0.8, dashed)
#Usage: python 93_plot_attribution_overview.py [tag, default <coracle_utils.LATEST_INIT>_dGMT2025_coraltemp] [spec, default v2_mixed]
#-> figs/Nino_forecast/<spec>/attribution_overview_<tag>.png

tag=next((a for a in sys.argv[1:] if a.startswith("20")),LATEST_INIT + "_dGMT2025_coraltemp")
SPEC=next((a for a in sys.argv[1:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
sys.argv=[sys.argv[0],SPEC,"rule=k"]     #read by 21 at import (bleaching thresholds 10 / 30); its exposure columns are replaced below
P21=importlib.import_module("21_plot_exceedance_FAFR")
M=pd.read_csv("data/pixel_metrics_" + tag + "_" + SPEC + ".csv")
E=pd.read_csv("data/exceedance_curves_pixels_" + tag + "_leads2-7_" + SPEC + ".csv")

#### a: map ####
res=0.25
G=M[M.valid_Bleaching30].copy()
G["lat"]=np.floor(G.lat/res)*res+res/2
G["lon"]=np.floor(G.lon/res)*res+res/2
G["low"]=G.P_Bleaching30_fact<0.1
B=G.groupby(["lat","lon"]).agg(fafr=("FAFR_Bleaching30","median"),low=("low","mean")).reset_index()
B["low"]=B.low>0.5
proj=ccrs.EqualEarth(central_longitude=180)
data_crs=ccrs.PlateCarree()
fig=plt.figure(figsize=(WIDTH,5.2))
gs=gridspec.GridSpec(2,2,figure=fig,height_ratios=[1.3,1],hspace=0.3,wspace=0.25,left=0.08,right=0.98,top=0.985,bottom=0.1)
ax=fig.add_subplot(gs[0,:],projection=proj)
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
p_bounds=[0,0.2,0.4,0.6,0.8,1.0]
cmap=mcolors.ListedColormap(plt.get_cmap("Reds")(np.linspace(0.15,1,len(p_bounds)-1)))
norm=mcolors.BoundaryNorm(p_bounds,cmap.N)
L=B[B.low|~np.isfinite(B.fafr)]
ax.scatter(L.lon,L.lat,c=[(0.75,0.75,0.75,1)],s=0.6,lw=0,transform=data_crs,zorder=2)
H=B[~B.low&np.isfinite(B.fafr)].sort_values("fafr")
ax.scatter(H.lon,H.lat,c=cmap(norm(H.fafr.clip(0,1).values)),s=0.6,lw=0,transform=data_crs,zorder=3)
cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=norm),ax=ax,orientation="horizontal",fraction=0.06,pad=0.03,aspect=40,shrink=0.5)
cb.set_label("Fraction of attributable forecast risk, heat-driven bleaching ≥ 30%")
cb.set_ticks(p_bounds)
ax.legend(handles=[Line2D([],[],marker="o",ls="",color=(0.75,0.75,0.75,1),ms=3,label="P(bleaching ≥ 30%) < 0.1")],frameon=False,
	loc="lower left",bbox_to_anchor=(0.53,0.025),borderaxespad=0,handletextpad=0.2,fontsize=5.5)
ax.text(0.0,1.03,"a",transform=ax.transAxes,fontweight="bold",fontsize=LETTER)

#### b, c: curves (21's panels) ####
axb=fig.add_subplot(gs[1,0])
P21.exceedance_panel(axb,E,"Global","Bleaching",lw=1.5)
axb.set_xlabel("Peak heat-driven bleaching (% of colonies)")
axb.set_ylabel("Reef locations exceeding level (%)")
axb.legend(*[x[::-1] for x in axb.get_legend_handles_labels()],frameon=False,loc="upper right")
axc=fig.add_subplot(gs[1,1])
#Locations at risk: P_f >= 0.1 (passed to fafr_panel as its exposure column)
Mr=M.copy()
for t in (10,30):
	Mr["exposed_Bleaching" + str(t) + "_fact"]=Mr["P_Bleaching" + str(t) + "_fact"]>=0.1
P21.fafr_panel(axc,Mr,"Global","Bleaching",[10,30],lw=1.5,fontsize=6.5,marks=(0.5,0.8))     #0.8: "vast majority" (user 2026-11-05)
axc.set_xlabel("Fraction of attributable forecast risk threshold")
axc.set_ylabel("Locations at risk exceeding level (%)")
axc.legend(frameon=False,loc="lower left")
for a_,l_ in [(axb,"b"),(axc,"c")]:
	a_.set_ylim(0,100)
	a_.grid(axis="y",color="0.92",lw=0.5)
	a_.spines[["top","right"]].set_visible(False)
	a_.text(-0.02,1.04,l_,transform=a_.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fn="figs/Nino_forecast/" + SPEC + "/attribution_overview_" + tag + ".png"
fig.savefig(fn,dpi=300)
print("Saved",fn)
