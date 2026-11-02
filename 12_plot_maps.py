import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figstyle()
import matplotlib.colors as mcolors
from matplotlib.lines import Line2D
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import sys
import os

#Combined forecast (left) and attribution (right) maps, 4 x 2 at 183 mm width (run locally on 11_map_data.py
#output, or all forecast locations with "pixels"):
# a month of peak DHW (hollow: peak in the first forecast month, i.e. largely observed heat; explained in the caption)
# b exposure to DHW >= 4 with/without current warming
# c peak DHW (ensemble median)          d attributable peak DHW (same colour scale as c)
# e probability of DHW >= 4             f fraction of attributable forecast risk, DHW >= 8
# g peak heat-driven bleaching          h attributable peak bleaching (same colour scale as g)
#Hollow markers on the right: 5th percentile <= 0.
#Usage: python 12_plot_maps.py <tag, e.g. 2026-10_dGMT2025_coraltemp> [pixels: all forecast locations,
#binned to 0.25 deg, from 19_pixels_aggregate.py] [spec]
#spec (v2_mixed / v2_linear; pixels only): bleaching of the impact models of 53 (19 <tag> <spec>) -> figs/Nino_forecast/<spec>/;
#d and h then show attributable peak DHW / bleaching as % of the forecast peak (user 2026-10-30): ratio of the medians per
#0.25 deg cell (attributable: median over realisations; peak: ensemble median), clipped to 0-100, grey where the
#forecast peak is below 1 DHW / 2% bleaching

tag=sys.argv[1]
init=tag[:7]
pixels=len(sys.argv)>2 and sys.argv[2]=="pixels"
SPEC=next((a for a in sys.argv[2:] if a in ("v2_mixed","v2_linear")),None)
SUF="" if SPEC is None else "_" + SPEC
FIGDIR="figs/Nino_forecast/" + (SPEC + "/" if SPEC else "")
os.makedirs(FIGDIR,exist_ok=True)
MS=0.5 if pixels else 2

def bin_pixels(P,res=0.25):
	"""All forecast locations (19_pixels_aggregate.py) aggregated to res-degree cells: medians of
	continuous fields, majority of flags; renamed to the site map-data columns."""
	#Exposure categories: 50% rule (19 writes the tuned-k rule as exposed_* and the 50% rule as exposed_*_50 since 2026-11-02)
	if "exposed_DHW4_fact_50" in P:
		P=P.drop(columns=["exposed_DHW4_fact","exposed_DHW4_cf"]).rename(columns={"exposed_DHW4_fact_50":"exposed_DHW4_fact","exposed_DHW4_cf_50":"exposed_DHW4_cf"})
	P=P.rename(columns={"P_DHW4_fact":"P4_fact","P_DHW8_fact":"P8_fact","exposed_DHW4_fact":"exposed4_fact",
		"exposed_DHW4_cf":"exposed4_cf","FAFR_DHW8":"FAR8"})
	P["lat"]=np.floor(P.lat/res)*res+res/2
	P["lon"]=np.floor(P.lon/res)*res+res/2
	cols=["peak_DHW","peak_bleach","P4_fact","P8_fact","dDHW_median","dDHW_p05","FAR8","dBleach_median","dBleach_p05"]
	G=P.groupby(["lat","lon"])
	B=G[cols].median()
	B["peak_lead_month"]=G.peak_lead_month.median().round()
	for c in ["exposed4_fact","exposed4_cf"]:
		B[c]=G[c].mean()>=0.5
	return B.reset_index()

if pixels:
	D=bin_pixels(pd.read_csv("data/pixel_metrics_" + tag + SUF + ".csv"))
	tag="pixels_" + tag
else:
	D=pd.read_csv("data/map_data_" + tag + ".csv")
#Coracle map convention (10_plot_Fig2.py): equal-area Equal Earth projection centred on 180, light grey
#land with coastlines, no frame, cropped to 40S-40N; ocean left white (no stock image) so colour scales stay legible
proj=ccrs.EqualEarth(central_longitude=180)
data_crs=ccrs.PlateCarree()

def base_map(ax):
	ax.set_global()
	ax.spines["geo"].set_visible(False)
	ax.add_feature(cfeature.LAND,facecolor="0.88",edgecolor="none",zorder=1)
	ax.add_feature(cfeature.COASTLINE,linewidth=0.3,zorder=1)
	ax.set_ylim(proj.transform_point(0,-40,data_crs)[1],proj.transform_point(0,40,data_crs)[1])
	#Outline of the cropped map following the projection edge: 40S and 40N parallels and the curved
	#map-edge meridians (central_longitude +/- 180)
	lat=np.linspace(-40,40,200)
	lon=np.linspace(-179.999,179.999,400)
	edge_w=np.full(lat.size,-179.999)
	edge_e=np.full(lat.size,179.999)
	xs=np.concatenate([lon,edge_e,lon[::-1],edge_w])
	ys=np.concatenate([np.full(lon.size,-40),lat,np.full(lon.size,40),lat[::-1]])
	pts=proj.transform_points(ccrs.PlateCarree(central_longitude=180),xs,ys)
	ax.plot(pts[:,0],pts[:,1],color="k",lw=0.6,zorder=10,clip_on=False)

def scatter(ax,df,col,cmap,norm,hollow=None,s=MS):
	"""Sites coloured by col, highest values on top; hollow markers where hollow is True."""
	df=df.sort_values(col)
	h=np.zeros(len(df),bool) if hollow is None else hollow.loc[df.index].values
	c=cmap(norm(df[col].values))
	ax.scatter(df.lon[~h],df.lat[~h],c=c[~h],s=s,lw=0,transform=data_crs,zorder=2)
	ax.scatter(df.lon[h],df.lat[h],facecolors="none",edgecolors=c[h],s=s,lw=0.5,transform=data_crs,zorder=3)

def colorbar(fig,ax,cmap,norm,label,ticks=None,ticklabels=None,extend="neither"):
	sm=plt.cm.ScalarMappable(cmap=cmap,norm=norm)
	cb=fig.colorbar(sm,ax=ax,orientation="horizontal",fraction=0.08,pad=0.03,aspect=40,shrink=0.45,extend=extend)
	cb.set_label(label,fontsize=7)
	cb.ax.tick_params(labelsize=7)
	if ticks is not None:
		cb.set_ticks(ticks)
	if ticklabels is not None:
		cb.set_ticklabels(ticklabels)
	return cb

def colorbar_h(fig,ax,cmap,norm,label,ticks=None,ticklabels=None,left=False):
	"""Horizontal colourbar below a half-width map; left=True: shorter and left-aligned, leaving room for a legend."""
	cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=norm),ax=ax,orientation="horizontal",fraction=0.08,pad=0.03,
		aspect=30 if not left else 22,shrink=0.8 if not left else 0.6,anchor=(0.1,1.0) if left else (0.5,1.0))
	cb.set_label(label)
	if ticks is not None:
		cb.set_ticks(ticks)
	if ticklabels is not None:
		cb.set_ticklabels(ticklabels)
	return cb

#Small legends inside the map, in the South Pacific east of New Zealand (no reef locations), excluded from the layout
LEG_IN=dict(frameon=False,loc="lower left",bbox_to_anchor=(0.53,0.025),borderaxespad=0,handletextpad=0.2,handlelength=0.8,
	labelspacing=0.4,fontsize=5.5)

fig,axs=plt.subplots(4,2,figsize=(WIDTH,7.0),subplot_kw={"projection":proj},layout="constrained")
for i,ax in enumerate(axs.ravel()):
	base_map(ax)
	ax.text(0.0,1.03,"abcdefgh"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER)
none=D.peak_DHW<=0
grey=(0.75,0.75,0.75,1)

#Shared colour scales
dhw_bounds=[0,1,2,4,6,8,12,16,20]
dhw_cmap=mcolors.ListedColormap(plt.get_cmap("OrRd")(np.linspace(0.15,1,len(dhw_bounds))))
dhw_norm=mcolors.BoundaryNorm(dhw_bounds+[30],dhw_cmap.N)
bl_bounds=[0,2,5,10,20,30,40,50]
bl_cmap=mcolors.ListedColormap(plt.get_cmap("RdPu")(np.linspace(0.15,1,len(bl_bounds))))
bl_norm=mcolors.BoundaryNorm(bl_bounds+[100],bl_cmap.N)

#a: month of peak DHW (ordered Oct..Apr, single-hue ramp); grey: no heat stress forecast
ax=axs[0,0]
leads=np.arange(1,8)
months=pd.date_range(init + "-01",periods=7,freq="MS").strftime("%b")
cmap=mcolors.ListedColormap(plt.get_cmap("Purples")(np.linspace(0.45,1,7)))
norm=mcolors.BoundaryNorm(np.arange(0.5,8.5),7)
ax.scatter(D.lon[none],D.lat[none],color=grey,s=MS*0.6,lw=0,transform=data_crs,zorder=1.5)
scatter(ax,D[~none],"peak_lead_month",cmap,norm,hollow=(D.peak_lead_month==1))
colorbar_h(fig,ax,cmap,norm,"Month of peak DHW",ticks=leads,ticklabels=months)
leg=ax.legend(handles=[Line2D([],[],marker="o",ls="",color=grey,ms=2.5,label="No heat stress")],**LEG_IN)
leg.set_in_layout(False)

#b: exposure category (DHW>=4 in >=50% of members/realisations)
ax=axs[0,1]
cats=np.select([D.exposed4_fact & D.exposed4_cf,D.exposed4_fact & ~D.exposed4_cf],[2,1],0)
ccol={0:grey,1:"#eb6834",2:"#2a78d6"}
clab={1:"Only due to current warming",2:"Also without current warming",0:"Not exposed"}
for k in [0,2,1]:
	m=cats==k
	ax.scatter(D.lon[m],D.lat[m],color=ccol[k],s=MS,lw=0,transform=data_crs,zorder=2+k)
#Category legend in place of a colourbar
cb=colorbar_h(fig,ax,dhw_cmap,dhw_norm,"")
cb.ax.set_visible(False)
leg=ax.legend(handles=[Line2D([],[],marker="o",ls="",color=ccol[k],ms=3,label=clab[k]) for k in [1,2,0]],
	title="Exposed to DHW ≥ 4",frameon=False,loc="upper center",bbox_to_anchor=(0.5,-0.03),ncol=2,borderaxespad=0,
	handletextpad=0.2,columnspacing=0.7,fontsize=6.5)
leg.set_in_layout(False)

#c: peak DHW; d: attributable peak DHW (same scale)
scatter(axs[1,0],D,"peak_DHW",dhw_cmap,dhw_norm)
colorbar_h(fig,axs[1,0],dhw_cmap,dhw_norm,"Peak DHW (°C-weeks), ensemble median",ticks=dhw_bounds)
#Attributable share of the forecast peak (spec maps), shared scale for d and h
#Most shares are 60-100% (median ~90%): finer bins at the top
pct_bounds=[0,25,50,60,70,80,90,95,100]
pct_cmap=mcolors.ListedColormap(plt.get_cmap("YlOrBr")(np.linspace(0.15,1,len(pct_bounds)-1)))
pct_norm=mcolors.BoundaryNorm(pct_bounds,pct_cmap.N)

def share_panel(ax,peak,attr,p05,floor,label,greylabel):
	low=D[peak]<floor
	S=D[~low].assign(share=(100*D[attr]/D[peak]).clip(0,100)[~low])
	ax.scatter(D.lon[low],D.lat[low],color=grey,s=MS*0.6,lw=0,transform=data_crs,zorder=1.5)
	scatter(ax,S,"share",pct_cmap,pct_norm,hollow=(S[p05]<=0))
	colorbar_h(fig,ax,pct_cmap,pct_norm,label,ticks=pct_bounds)
	leg=ax.legend(handles=[Line2D([],[],marker="o",ls="",color=grey,ms=2.5,label=greylabel)],**LEG_IN)
	leg.set_in_layout(False)

if SPEC:
	share_panel(axs[1,1],"peak_DHW","dDHW_median","dDHW_p05",1,"Attributable peak DHW (% of peak DHW)","Peak DHW < 1")
else:
	scatter(axs[1,1],D,"dDHW_median",dhw_cmap,dhw_norm,hollow=(D.dDHW_p05<=0))
	colorbar_h(fig,axs[1,1],dhw_cmap,dhw_norm,"Attributable peak DHW (°C-weeks)",ticks=dhw_bounds)

#Binned scale for probabilities and fractions (as the other panels)
p_bounds=[0,0.2,0.4,0.6,0.8,1.0]

#e: probability of DHW>=4
cmap=mcolors.ListedColormap(plt.get_cmap("Blues")(np.linspace(0.15,1,len(p_bounds)-1)))
norm=mcolors.BoundaryNorm(p_bounds,cmap.N)
scatter(axs[2,0],D,"P4_fact",cmap,norm)
colorbar_h(fig,axs[2,0],cmap,norm,"Probability of DHW ≥ 4 (fraction of members)",ticks=p_bounds)

#f: fraction of attributable forecast risk of DHW>=8 (grey: forecast probability < 0.1)
ax=axs[2,1]
low=D.P8_fact<0.1
FAR=D.FAR8.clip(lower=0)
cmap=mcolors.ListedColormap(plt.get_cmap("Reds")(np.linspace(0.15,1,len(p_bounds)-1)))
norm=mcolors.BoundaryNorm(p_bounds,cmap.N)
ax.scatter(D.lon[low],D.lat[low],color=grey,s=MS*0.6,lw=0,transform=data_crs,zorder=1.5)
scatter(ax,D[~low].assign(FAR=FAR[~low]),"FAR",cmap,norm)
colorbar_h(fig,ax,cmap,norm,"Fraction of attributable forecast risk, DHW ≥ 8",ticks=p_bounds)
leg=ax.legend(handles=[Line2D([],[],marker="o",ls="",color=grey,ms=2.5,label="Forecast probability < 0.1")],**LEG_IN)
leg.set_in_layout(False)

#g: peak heat-driven bleaching; h: attributable peak bleaching (same scale, global impact model)
scatter(axs[3,0],D,"peak_bleach",bl_cmap,bl_norm)
colorbar_h(fig,axs[3,0],bl_cmap,bl_norm,"Peak heat-driven bleaching (%)",ticks=bl_bounds)
if SPEC:
	share_panel(axs[3,1],"peak_bleach","dBleach_median","dBleach_p05",2,"Attributable peak bleaching (% of peak bleaching)","Peak bleaching < 2%")
else:
	scatter(axs[3,1],D,"dBleach_median",bl_cmap,bl_norm,hollow=(D.dBleach_p05<=0))
	colorbar_h(fig,axs[3,1],bl_cmap,bl_norm,"Attributable peak bleaching (%)",ticks=bl_bounds)

fig.savefig(FIGDIR + "maps_combined_" + tag + ".png",dpi=300)
print("Saved " + FIGDIR + "maps_combined_" + tag + ".png")
