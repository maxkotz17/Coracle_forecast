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

#Forecast and attribution maps at the Coracle sites (run locally on 11_map_data.py output).
#4 x 1 layout at 183 mm width. Forecast figure: a month of peak DHW (hollow: peak in the first forecast month, i.e. largely
#observed heat), b ensemble probability of DHW>=4, c peak DHW, d peak heat-driven bleaching.
#Attribution figure: a attributable dDHW, b exposure to DHW>=4 with/without current warming,
#c fraction of attributable forecast risk of DHW>=8, d attributable peak bleaching. Hollow: 5th percentile <= 0.
#Usage: python 12_plot_maps.py <tag, e.g. 2026-10_dGMT2025_coraltemp> [pixels: all forecast locations,
#binned to 0.25 deg, from 19_pixels_aggregate.py]

tag=sys.argv[1]
init=tag[:7]
pixels=len(sys.argv)>2 and sys.argv[2]=="pixels"
MS=0.5 if pixels else 2

def bin_pixels(P,res=0.25):
	"""All forecast locations (19_pixels_aggregate.py) aggregated to res-degree cells: medians of
	continuous fields, majority of flags; renamed to the site map-data columns."""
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
	D=bin_pixels(pd.read_csv("data/pixel_metrics_" + tag + ".csv"))
	tag="pixels_" + tag
else:
	D=pd.read_csv("data/map_data_" + tag + ".csv")
#Coracle map convention (10_plot_Fig2.py): equal-area Equal Earth projection centred on 180, dark grey
#land with coastlines, no frame, cropped to 40S-40N; ocean left white (no stock image) so colour scales stay legible
proj=ccrs.EqualEarth(central_longitude=180)
data_crs=ccrs.PlateCarree()

def base_map(ax):
	ax.set_global()
	ax.spines["geo"].set_visible(False)
	ax.add_feature(cfeature.LAND,facecolor="darkgray",edgecolor="none",zorder=1)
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

#Legends in the empty south-east Pacific
#Legends below the map at its left edge, beside the (shrunk, centred) colourbar; excluded from the layout
LEG=dict(fontsize=7,frameon=False,loc="upper left",bbox_to_anchor=(0.0,-0.03),borderaxespad=0,handletextpad=0.3,handlelength=1)

def new_fig():
	fig,axs=plt.subplots(4,1,figsize=(WIDTH,9.4),subplot_kw={"projection":proj},layout="constrained")
	for i,ax in enumerate(axs.ravel()):
		base_map(ax)
		ax.text(0.005,1.03,"abcd"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER)
	return fig,axs.ravel()

none=D.peak_DHW<=0
grey=(0.75,0.75,0.75,1)

#### Forecast figure ####
fig,axs=new_fig()

#a: month of peak DHW (ordered Oct..Apr, single-hue ramp); grey: no heat stress forecast
leads=np.arange(1,8)
months=pd.date_range(init + "-01",periods=7,freq="MS").strftime("%b")
cmap=mcolors.ListedColormap(plt.get_cmap("Purples")(np.linspace(0.45,1,7)))
norm=mcolors.BoundaryNorm(np.arange(0.5,8.5),7)
axs[0].scatter(D.lon[none],D.lat[none],color=grey,s=MS*0.6,lw=0,transform=data_crs,zorder=1.5)
scatter(axs[0],D[~none],"peak_lead_month",cmap,norm,hollow=(D.peak_lead_month==1))
cb=colorbar(fig,axs[0],cmap,norm,"Month of peak DHW",ticks=leads,ticklabels=months)
leg=axs[0].legend(handles=[Line2D([],[],marker="o",ls="",mfc="none",mec="0.3",ms=3,label="Peak in first month\n(observed heat)"),
	Line2D([],[],marker="o",ls="",color=grey,ms=3,label="No heat stress")],**LEG)
leg.set_in_layout(False)

#b: probability of DHW>=4
cmap=plt.get_cmap("Blues")
norm=mcolors.Normalize(0,1)
scatter(axs[1],D,"P4_fact",cmap,norm)
colorbar(fig,axs[1],cmap,norm,"Probability of DHW ≥ 4 (fraction of members)")

#c: peak DHW
bounds=[0,1,2,4,6,8,12,16,20]
cmap=mcolors.ListedColormap(plt.get_cmap("OrRd")(np.linspace(0.15,1,len(bounds))))
norm=mcolors.BoundaryNorm(bounds+[30],cmap.N)
scatter(axs[2],D,"peak_DHW",cmap,norm)
colorbar(fig,axs[2],cmap,norm,"Peak DHW (°C-weeks), ensemble median",ticks=bounds)

#d: peak heat-driven bleaching
bounds=[0,5,10,20,30,40,50]
cmap=mcolors.ListedColormap(plt.get_cmap("RdPu")(np.linspace(0.15,1,len(bounds))))
norm=mcolors.BoundaryNorm(bounds+[100],cmap.N)
scatter(axs[3],D,"peak_bleach",cmap,norm)
colorbar(fig,axs[3],cmap,norm,"Peak heat-driven bleaching (%)",ticks=bounds)

os.makedirs("figs",exist_ok=True)
fig.savefig("figs/maps_forecast_" + tag + ".png",dpi=300)

#### Attribution figure ####
fig,axs=new_fig()

#a: attributable dDHW
bounds=[0,1,2,4,6,8,12,16]
cmap=mcolors.ListedColormap(plt.get_cmap("OrRd")(np.linspace(0.15,1,len(bounds))))
norm=mcolors.BoundaryNorm(bounds+[30],cmap.N)
scatter(axs[0],D,"dDHW_median",cmap,norm,hollow=(D.dDHW_p05<=0))
colorbar(fig,axs[0],cmap,norm,"Attributable peak DHW (°C-weeks)",ticks=bounds)

#b: exposure category (DHW>=4 in >=50% of members/realisations)
cats=np.select([D.exposed4_fact & D.exposed4_cf,D.exposed4_fact & ~D.exposed4_cf],[2,1],0)
ccol={0:grey,1:"#eb6834",2:"#2a78d6"}
clab={2:"Exposed without current warming",1:"Exposed only due to current warming",0:"Not exposed"}
for k in [0,2,1]:
	m=cats==k
	axs[1].scatter(D.lon[m],D.lat[m],color=ccol[k],s=MS,lw=0,transform=data_crs,zorder=2+k)
#Category legend in the (empty) colourbar slot below the map
axs[1].legend(handles=[Line2D([],[],marker="o",ls="",color=ccol[k],ms=3,
	label=clab[k] + ("" if pixels else " (" + str((cats==k).sum()) + ")")) for k in [0,2,1]],
	title="Exposure to DHW ≥ 4",fontsize=7,frameon=False,loc="upper center",bbox_to_anchor=(0.5,-0.02),ncol=3,borderaxespad=0)
#Empty colourbar slot keeps the panel aligned with the others
colorbar(fig,axs[1],cmap,norm,"")
fig.axes[-1].set_visible(False)

#c: fraction of attributable risk of DHW>=8 (grey: forecast probability < 0.1)
low=D.P8_fact<0.1
FAR=D.FAR8.clip(lower=0)
cmap=plt.get_cmap("Reds")
norm=mcolors.Normalize(0,1)
axs[2].scatter(D.lon[low],D.lat[low],color=grey,s=MS*0.6,lw=0,transform=data_crs,zorder=1.5)
scatter(axs[2],D[~low].assign(FAR=FAR[~low]),"FAR",cmap,norm)
cb=colorbar(fig,axs[2],cmap,norm,"Fraction of attributable forecast risk, DHW ≥ 8")
leg=axs[2].legend(handles=[Line2D([],[],marker="o",ls="",color=grey,ms=3,label="Forecast\nprobability < 0.1")],
	**LEG)
leg.set_in_layout(False)

#d: attributable bleaching (global impact model)
bounds=[0,2,5,10,20,30,40]
cmap=mcolors.ListedColormap(plt.get_cmap("RdPu")(np.linspace(0.15,1,len(bounds))))
norm=mcolors.BoundaryNorm(bounds+[100],cmap.N)
scatter(axs[3],D,"dBleach_median",cmap,norm,hollow=(D.dBleach_p05<=0))
colorbar(fig,axs[3],cmap,norm,"Attributable peak bleaching (% of colonies)",ticks=bounds)

fig.savefig("figs/maps_attribution_" + tag + ".png",dpi=300)
print("Saved figs/maps_forecast_" + tag + ".png, figs/maps_attribution_" + tag + ".png")
