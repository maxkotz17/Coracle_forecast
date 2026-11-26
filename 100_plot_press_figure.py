import sys
import os
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from coracle_utils import LATEST_INIT
from skillplots import rlab

#Press-release figure (user 2026-11-14; layout after Figure 2 of the Climate Impact Lab El Nino report, Sept 2026): mass bleaching
#(heat-driven bleaching >= 30%) forecast over the next six months in the Indian Ocean - Western Pacific and southern hemisphere.
#Centre: map from West Africa to the Great Barrier Reef (Tropical Atlantic and NW Pacific, past their peak season, cut off) of the
#probability of bleaching >= 30% at any time in lead months 2-7 (19 P_Bleaching30_fact over the 1000 realisations; 0.25 deg medians;
#OrRd as the peak-DHW maps); the three focal coral reef provinces coloured, other reefs in view dark grey.
#Pop-out panels (Western Indian Ocean, Coral Triangle, Great Barrier Reef; style of 97 paper): % of locations with bleaching >= 30%,
#observed August-October 2026 (black; counterfactual observed blue; 99's file, rule kn on observed DHW as 89) and the forecast of the
#latest initialisation (solid red: nested k rule; dashed red: 50% rule; counterfactual forecast blue, same rules; 19).
#"global" (user 2026-11-26): global map (Equal Earth centred on 160E as mapstyle.py, 36S-36N) of all five forecast provinces, with the
#Tropical Atlantic and NW Pacific panels above the map and the three panels above below it; colour bar in the free top-left slot.
#Colour bar title (user 2026-11-26, both variants): "Likelihood of mass bleaching (%)" (window and threshold in the caption).
#Percentages are of coral reef area (Allen Coral Atlas Coral/Algae weights of 19 / 99, user 2026-11-26).
#Usage: python 100_plot_press_figure.py [tag, default <LATEST_INIT>_dGMT2025_coraltemp] [spec, default v2_mixed] [global]
#-> figs/Nino_forecast/<spec>/press_figure_<tag>[_global].{png,pdf}

tag=next((a for a in sys.argv[1:] if a.startswith("20")),LATEST_INIT + "_dGMT2025_coraltemp")
SPEC=next((a for a in sys.argv[1:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
GLOBAL="global" in sys.argv[1:]
BOTTOM=["Western_Indian_Ocean","Coral_Triangle","GBR"]
TOP=["NW_Pacific","Caribbean"] if GLOBAL else []
FOCUS=BOTTOM+TOP
#Province outlines (user 2026-11-14, instead of boxes): smoothed envelope of all reef locations of each province (buffer BUF deg,
#closing with CLOSE deg, simplified), so they follow the provinces exactly (WIO incl. South India / Sri Lanka and the Bay of Bengal,
#Coral Triangle incl. north and west Australia); leader lines to the outline point nearest to each panel
BUF,CLOSE=2,6
CENTRAL=160 if GLOBAL else 72
EXTENT=[CENTRAL-179.9,CENTRAL+179.9,-36,36] if GLOBAL else [-20,165,-36,26]
FCOL="#d62828"
CCOL="#2a78d6"
OCOL="#1a1a1a"
CBTITLE="Likelihood of mass bleaching (%)"
matplotlib.rcParams.update({"font.size":7.5,"axes.labelsize":7.5,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7.5})

#Map data
P=pd.read_csv("data/pixel_metrics_" + tag + "_" + SPEC + ".csv")
P=P[P.region.isin(FOCUS)&P.valid_Bleaching30]
res=0.25
P["lat"]=np.floor(P.lat/res)*res+res/2
P["lon"]=np.floor(P.lon/res)*res+res/2
M=P.groupby(["lat","lon"]).P_Bleaching30_fact.median().reset_index().sort_values("P_Bleaching30_fact")
L=pd.read_csv("data/location_regions.csv")
L=L[~L.region.isin(FOCUS)]
L=pd.DataFrame({"lat":np.floor(L.lat/res)*res+res/2,"lon":np.floor(L.lon/res)*res+res/2}).drop_duplicates()

#Time series
T=pd.read_csv("data/region_timeseries_pixels_" + tag + "_" + SPEC + ".csv",parse_dates=["month"])
T=T[(T.variable=="Bleaching")&(T.threshold==30)]
fobs="data/obs_cf_2026_" + SPEC + ".csv"
if os.path.exists(fobs):
	O=pd.read_csv(fobs,parse_dates=["month"])
	O=O[(O.variable=="Bleaching")&(O.threshold==30)&(O.rule=="kn")]
else:
	print("No counterfactual observed series yet (99): observed only")
	O=pd.read_csv("data/obs_nino_region_timeseries_" + SPEC + "_kn_high.csv",parse_dates=["month"])
	O=O[(O.start==2026)&(O.variable=="Bleaching")&(O.threshold==30)].assign(scenario="fact")
X0=pd.Timestamp("2026-08-01")
O=O[O.month>=X0]
W0,W1=T.month.min(),T.month.max()

#Layout (figure fractions): map axes, bottom / top panel rows
if GLOBAL:
	H=6.1                                       #layout in inches from the bottom
	fig=plt.figure(figsize=(WIDTH,H))
	map_rect=[0.01,2.12/H,0.98,1.95/H]
	pw,ph,py,pyt=0.26,1.1/H,0.55/H,4.55/H
	cax_rect=[0.075,5.25/H,0.2,0.1/H]
else:
	fig=plt.figure(figsize=(WIDTH,5.0))
	map_rect=[0.02,0.43,0.96,0.55]
	pw,ph,py=0.26,0.24,0.1
	cax_rect=[0.112,0.885,0.13,0.014]
px=lambda k:0.07+k*0.315
proj=ccrs.EqualEarth(central_longitude=CENTRAL)
axm=fig.add_axes(map_rect,projection=proj)
#Equal Earth as the other maps, clipped to EXTENT along a meridian / parallel outline (curved sides; user 2026-11-14)
import matplotlib.path as mpath
def lonlat_path(lo0,lo1,la0,la1,n=200):
	lo=np.linspace(lo0,lo1,n)
	la=np.linspace(la0,la1,n)
	return np.concatenate([np.c_[lo,np.full(n,la0)],np.c_[np.full(n,lo1),la],np.c_[lo[::-1],np.full(n,la1)],np.c_[np.full(n,lo0),la[::-1]]])
xy=proj.transform_points(ccrs.PlateCarree(central_longitude=CENTRAL),*(lonlat_path(*EXTENT)-[CENTRAL,0]).T)[:,:2]
axm.set_xlim(xy[:,0].min(),xy[:,0].max())
axm.set_ylim(xy[:,1].min(),xy[:,1].max())
axm.set_boundary(mpath.Path(xy),transform=axm.transData)
#Background as Coracle's maps (../Coracle/10_plot_Fig2.py): stock image ocean, dark grey land
axm.stock_img()
axm.add_feature(cfeature.LAND,facecolor="darkgray",zorder=10)
axm.add_feature(cfeature.COASTLINE,linewidth=0.4,zorder=11)
axm.spines["geo"].set_edgecolor("0.2")
axm.spines["geo"].set_linewidth(0.6)
bounds=[0,0.2,0.4,0.6,0.8,1.0]
cmap=mcolors.ListedColormap(plt.get_cmap("OrRd")(np.linspace(0.2,1,len(bounds)-1)))
norm=mcolors.BoundaryNorm(bounds,cmap.N)
ms=0.9 if GLOBAL else 1.6
axm.scatter(L.lon,L.lat,color="0.3",s=ms*0.75,lw=0,transform=ccrs.PlateCarree(),zorder=20)
axm.scatter(M.lon,M.lat,c=cmap(norm(M.P_Bleaching30_fact.values)),s=ms,lw=0,transform=ccrs.PlateCarree(),zorder=21)
cax=fig.add_axes(cax_rect)
cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=norm),cax=cax,orientation="horizontal")
cb.set_ticks(bounds)
cb.set_ticklabels(["0","20","40","60","80","100"])
cb.outline.set_linewidth(0.4)
cax.tick_params(length=2,width=0.4,labelsize=6.5)
cax.set_title(CBTITLE,fontsize=7,loc="left",pad=3)
lb=cax.get_position()
fig.legend(handles=[Line2D([],[],marker="o",ls="",color="0.3",ms=3,label="Other reefs")],frameon=False,loc="upper left",
	bbox_to_anchor=(lb.x0-0.017,lb.y0-0.3/H if GLOBAL else lb.y0-0.022),handletextpad=0.1,fontsize=6.5)

#Province outlines
import shapely
LA=pd.read_csv("data/location_regions.csv")
#pieces either side of the map's cut meridian (CENTRAL - 180), so no outline crosses the map
CUT=(CENTRAL+180+180)%360-180
SIDES=[shapely.box(-180,EXTENT[2],CUT-0.2,EXTENT[3]),shapely.box(CUT+0.2,EXTENT[2],180,EXTENT[3])] if GLOBAL else [shapely.box(EXTENT[0],EXTENT[2],EXTENT[1],EXTENT[3])]
def envelope(reg):
	x=LA[LA.region==reg]
	p=np.unique(np.round(np.c_[x.lon,x.lat]*2)/2,axis=0)       #0.5 deg grid first (fast)
	return shapely.union_all(shapely.buffer(shapely.points(p),BUF,quad_segs=4)).buffer(CLOSE).buffer(-CLOSE).simplify(0.2)
ENV={reg:envelope(reg) for reg in FOCUS}
#Coral Triangle minus its neighbours, so outlines meet instead of crossing (Torres Strait, Andaman Sea / Bay of Bengal, Philippines - Ryukyu)
ENV["Coral_Triangle"]=ENV["Coral_Triangle"].difference(shapely.union_all([ENV[r] for r in FOCUS if r!="Coral_Triangle"]))
def outline(reg,min_area=2):
	out=[]
	for side in SIDES:
		g=ENV[reg].intersection(side)
		out+=[p for p in getattr(g,"geoms",[g]) if p.area>=min_area]
	return out

def panel(ax,reg,first):
	"""Observed / forecast / counterfactual % of reef area with bleaching >= 30% for one province."""
	ax.axvspan(W0-pd.Timedelta(days=15),W1+pd.Timedelta(days=15),color="#f0f0f0",lw=0,zorder=0)
	for sc,col in [("cf",CCOL),("fact",FCOL)]:
		d=T[(T.region==reg)&(T.scenario==sc)]
		o=O[(O.region==reg)&(O.scenario==sc)].sort_values("month")
		for rule,ls,lw in [("p50",(0,(3,1.5)),1.1),("kn","-",1.5)]:
			x=d[d.rule==rule].sort_values("month")
			#bridge from the last observed month to the first forecast month, in the forecast's colour (no gap: Oct observed, Nov forecast)
			xm=pd.concat([o.month.iloc[-1:],x.month])
			xv=np.r_[o.pct.iloc[-1:].values,x["median"].values]
			ax.plot(xm,xv,color=col,lw=lw,ls=ls,solid_capstyle="round",zorder=4 if sc=="fact" else 3)
		ax.plot(o.month,o.pct,color=OCOL if sc=="fact" else CCOL,lw=1.5,solid_capstyle="round",zorder=5)
	f=T[(T.region==reg)&(T.scenario=="fact")&(T.rule=="kn")]["median"].max()
	c=T[(T.region==reg)&(T.scenario=="cf")&(T.rule=="kn")]["median"].max()
	ax.set_title(rlab[reg],loc="left",fontsize=8.5,fontweight="bold",pad=12)
	ax.text(0,1.03,"Up to " + str(int(round(f))) + "% of reefs (" + str(int(round(c))) + "% without warming)",transform=ax.transAxes,fontsize=6.8,color="0.3")
	ax.set_xlim(X0-pd.Timedelta(days=12),W1+pd.Timedelta(days=12))
	ax.set_xticks(pd.date_range(X0,W1,freq="MS"))
	ax.set_xticklabels([(m.strftime("%b") + ("\n" + str(m.year) if m.month in (8,2) else "")) if m.month in (8,11,2,5) else "" for m in pd.date_range(X0,W1,freq="MS")])
	ax.set_ylim(-2,104)
	ax.set_yticks([0,25,50,75,100])
	if first:
		ax.set_ylabel("Reefs with mass bleaching (%)")
	else:
		ax.set_yticklabels([])
	ax.tick_params(length=2.5,width=0.6,color="black")
	ax.spines[["top","right"]].set_visible(False)
	ax.spines[["left","bottom"]].set_linewidth(0.6)
	ax.grid(axis="y",color="0.75",lw=0.5,ls=(0,(3,3)),zorder=1)

def leader(ax,reg,anchor):
	"""Province outline on the map and a leader line from the panel's anchor point (axes fraction) to its nearest point."""
	pts=[]
	for poly in outline(reg):
		lo,la=np.asarray(poly.exterior.coords).T
		bx=proj.transform_points(ccrs.PlateCarree(),lo,la)[:,:2]
		axm.plot(bx[:,0],bx[:,1],color="black",lw=0.8 if not GLOBAL else 0.6,zorder=30)
		pts.append(bx)
	pts=np.concatenate(pts)
	a=ax.transAxes.transform(anchor)
	i=np.argmin(((axm.transData.transform(pts)-a)**2).sum(1))
	fig.add_artist(ConnectionPatch(xyA=anchor,coordsA=ax.transAxes,xyB=pts[i],coordsB=axm.transData,color="black",lw=0.6,zorder=10))

#Pop-out panels: below the map (focal provinces), above it in the global variant (Tropical Atlantic, NW Pacific: slots 2 and 3; slot 1
#holds the colour bar)
for k,reg in enumerate(BOTTOM):
	ax=fig.add_axes([px(k),py,pw,ph])
	panel(ax,reg,k==0)
	leader(ax,reg,(0.5,1.3))
for k,reg in enumerate(TOP):
	ax=fig.add_axes([px(k+1),pyt,pw,ph])
	panel(ax,reg,False)
	ax.set_yticklabels([0,25,50,75,100]) if k==0 else None
	leader(ax,reg,(0.5,-0.3))
h=[Line2D([],[],color=OCOL,lw=1.5,label="Observed"),
	Line2D([],[],color=FCOL,lw=1.5,label="Forecast"),
	Line2D([],[],color=FCOL,lw=1.1,ls=(0,(3,1.5)),label="Forecast, lower bound"),
	Line2D([],[],color=CCOL,lw=1.5,label="Without global warming"),
	Line2D([],[],color=CCOL,lw=1.1,ls=(0,(3,1.5)),label="Without global warming, lower bound")]
fig.legend(handles=h,loc="lower center",ncol=5,frameon=False,bbox_to_anchor=(0.5,-0.005),handlelength=2.2,columnspacing=1.3)
fn="figs/Nino_forecast/" + SPEC + "/press_figure_" + tag + ("_global" if GLOBAL else "")
fig.savefig(fn + ".png",dpi=300,bbox_inches="tight")
fig.savefig(fn + ".pdf",bbox_inches="tight")
print("Saved",fn + ".png")
