import sys
import os
import glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.path as mpath
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import shapely
import shapely.geometry
import json

#Press-release figures (user 2026-11-14; layout after Figure 2 of the Climate Impact Lab El Nino report, Sept 2026): severe bleaching
#(heat-driven bleaching >= 30%) forecast over the next six months. Plotted ONLY from the data files of 100_press_data.py
#(press/<init>/data/, the files shared with the press team; README.txt there). Self-contained: no other module of this repository is needed (user 2026-12-08).
#All figures in press/<init>/figures/ (user 2026-12-08). Time series in two versions: tuned k alone ("at risk"; plain file
#names) and, suffix _high_risk, tuned k (solid, "at risk") together with the 50% rule (dashed, "at high risk" = at least half of the realisations reach
#severe bleaching); the 50% rule is never plotted alone. Maps show the likelihood (rule-free). Every element as .svg (editable text,
#svg.fonttype none) with a .png preview (user 2026-11-30):
# composite[_high_risk][_outlines]      map of the Western Indian Ocean - Coral Triangle - GBR with the three pop-out time series
# map_indopacific[_outlines]                       that map alone
# map_caribbean_likelihood_observed2026[_outlines]   the Caribbean (not the whole Tropical Atlantic province) alone: likelihood of severe
#                                                  bleaching in May-October 2026 from the observed DHW (user 2026-12-08; replaces the maps of
#                                                  the forecast likelihood and of the central estimate of % bleached)
# map_indopacific_without_warming, map_caribbean_likelihood_observed2026_without_warming   the same two maps without current global warming
# timeseries_<province>[_high_risk]     one time series per province with a severe-bleaching forecast (incl. Tropical Atlantic; no NW Pacific since 2026-12-06); timeseries_legend[_high_risk]
#Map quantity: likelihood of bleaching >= 30% at any time in lead months 2-7 (0.25 deg cells; OrRd), colour bar "Chance of severe
#bleaching (%)". Only reefs with a forecast are drawn (user 2026-11-30: no "other reefs"). _outlines: with the coral reef province outlines
#(coral_region_outlines.geojson); the composite's leader lines point to the outline either way.
#Tropical Atlantic time series (user 2026-12-08): observed from May 2026, header = % at risk at any time in May-October 2026 (observed).
#Time series: % of reef area with severe bleaching under the rule, forecast (red) and forecast without current warming (blue) of the latest
#initialisation; observed August-October 2026 (black) and observed without warming (blue); the segment from the last observed month to the
#first forecast month is drawn in the observed colour (the forecast starts in the initialisation month). Header "Up to X% of reefs (Y%
#without warming)" = headline_<rule>.csv. The global variant of 2026-11-26 was replaced by the separate Caribbean maps (user 2026-11-30).
#Usage (from any folder): python press/100_plot_press_figure.py [initialisation YYYY-MM, default the latest in press/]

HERE=os.path.dirname(os.path.abspath(__file__))
INIT=sys.argv[1] if len(sys.argv)>1 else sorted(os.path.basename(os.path.dirname(d)) for d in glob.glob(os.path.join(HERE,"20??-??","data")))[-1]
BASE=os.path.join(HERE,INIT,"")
WIDTH=183/25.4                          #183 mm (Nature double column)
DATA=BASE + "data/"
OUT=BASE + "figures/"
os.makedirs(OUT,exist_ok=True)
FOCUS=["Western_Indian_Ocean","Coral_Triangle","GBR"]
ALL=FOCUS+["Caribbean"]
EXT_IP=[-20,165,-36,26]                 #Indo-Pacific map (West Africa - GBR)
EXT_CA=[-98,-58,8,31]                   #Caribbean incl. the Gulf of Mexico, Florida and the Bahamas
FCOL="#d62828"
CCOL="#2a78d6"
OCOL="#1a1a1a"
matplotlib.rcParams.update({"font.size":7.5,"axes.labelsize":7.5,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7.5,
	"svg.fonttype":"none"})
res=0.25

def save(fig,name):
	for ext in ["svg","png"]:
		fig.savefig(OUT + name + "." + ext,dpi=300,bbox_inches="tight")
	plt.close(fig)
	print("Saved",OUT + name + ".{svg,png}")

#### Data (100_press_data.py) ####
MP=pd.read_csv(DATA + "map_forecast_likelihood.csv").sort_values("likelihood_pct",kind="stable")
MO=pd.read_csv(DATA + "map_caribbean_likelihood_observed2026.csv").sort_values("likelihood_pct",kind="stable")
T=pd.concat([pd.read_csv(DATA + "timeseries_" + r + ".csv",parse_dates=["month"]).assign(rule=r) for r in ("kn","p50")])
H={r:pd.read_csv(DATA + "headline_" + r + ".csv").set_index("region") for r in ("kn","p50")}
ENV={f["properties"]["region"]:shapely.geometry.shape(f["geometry"]) for f in json.load(open(DATA + "coral_region_outlines.geojson"))["features"]}
NAME=H["kn"].province                    #region -> name shown
F=T[T.series.str.startswith("forecast")]
X0=T[T.series=="observed"].groupby("region").month.min()      #August 2026, Tropical Atlantic May 2026
W0,W1=F.month.min(),F.month.max()

#### Map helpers ####
P_BOUNDS=[0,25,50,75,100]
P_CMAP=mcolors.ListedColormap(plt.get_cmap("OrRd")(np.linspace(0.2,1,len(P_BOUNDS)-1)))
def map_axes(fig,rect,ext):
	"""Equal Earth map clipped to ext along meridians / parallels (curved sides), Coracle background."""
	central=(ext[0]+ext[1])/2
	proj=ccrs.EqualEarth(central_longitude=central)
	ax=fig.add_axes(rect,projection=proj)
	n=100
	lo,la=np.linspace(ext[0],ext[1],n),np.linspace(ext[2],ext[3],n)
	path=np.concatenate([np.c_[lo,np.full(n,ext[2])],np.c_[np.full(n,ext[1]),la],np.c_[lo[::-1],np.full(n,ext[3])],np.c_[np.full(n,ext[0]),la[::-1]]])
	xy=proj.transform_points(ccrs.PlateCarree(),*path.T)[:,:2]
	ax.set_xlim(xy[:,0].min(),xy[:,0].max())
	ax.set_ylim(xy[:,1].min(),xy[:,1].max())
	ax.set_boundary(mpath.Path(xy),transform=ax.transData)
	ax.stock_img()
	ax.add_feature(cfeature.LAND,facecolor="darkgray",zorder=10)
	ax.add_feature(cfeature.COASTLINE,linewidth=0.4,zorder=11)
	ax.spines["geo"].set_edgecolor("0.2")
	ax.spines["geo"].set_linewidth(0.6)
	return ax,proj
def inbox(D,ext):
	return D[(D.lon>=ext[0])&(D.lon<=ext[1])&(D.lat>=ext[2])&(D.lat<=ext[3])]
def points(ax,D,col,cmap,bounds,s,extend=False):
	norm=mcolors.BoundaryNorm(bounds,cmap.N,extend="max" if extend else "neither")
	ax.scatter(D.lon,D.lat,c=cmap(norm(D[col].values)),s=s,lw=0,transform=ccrs.PlateCarree(),zorder=21)
	return norm
def colorbar(fig,rect,cmap,norm,bounds,title,labels=None,extend=False):
	cax=fig.add_axes(rect)
	cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=norm),cax=cax,orientation="horizontal",extend="max" if extend else "neither",
		extendfrac=0.08)
	cb.set_ticks(bounds)
	cb.set_ticklabels(labels or [str(b) for b in bounds])
	cb.outline.set_linewidth(0.4)
	cax.tick_params(length=2,width=0.4,labelsize=6.5)
	cax.set_title(title,fontsize=7,loc="center",pad=3)
def outline(ax,proj,reg,ext,draw,min_area=2):
	"""Province outline within ext (drawn if draw); returns its points in map coordinates (for leader lines)."""
	g=ENV[reg].intersection(shapely.box(ext[0],ext[2],ext[1],ext[3]))
	pts=[]
	for poly in [p for p in getattr(g,"geoms",[g]) if p.area>=min_area]:
		lo,la=np.asarray(poly.exterior.coords).T
		bx=proj.transform_points(ccrs.PlateCarree(),lo,la)[:,:2]
		if draw:
			ax.plot(bx[:,0],bx[:,1],color="black",lw=0.8,zorder=30)
		pts.append(bx)
	return np.concatenate(pts)

#### Time-series helper ####
DASH=(0,(2.2,1.6))
def header(reg,high):
	"""Numbers above the panel: peak of the forecast; Tropical Atlantic the observed season, any time in May-October 2026 (user 2026-12-08)."""
	season=np.isfinite(H["kn"].loc[reg,"observed_may_oct_2026_pct"])
	cols=["observed_may_oct_2026_pct","observed_may_oct_2026_without_warming_pct"] if season else ["peak_forecast_pct","peak_forecast_without_warming_pct"]
	(f,c),(fh,ch)=[[str(int(round(v))) + "%" for v in H[r].loc[reg,cols]] for r in ("kn","p50")]
	if high:
		return ("May\u2013Oct 2026: " if season else "Up to ") + f + " at risk, " + fh + " at high risk\n(" + c + " and " + ch + " without warming)"
	if season:
		return f + " of reefs at risk in May\u2013October 2026\n(" + c + " without warming)"
	return "Up to " + f + " of reefs (" + c + " without warming)"
def ts_panel(ax,reg,ylabel=True,high=False):
	ax.axvspan(W0-pd.Timedelta(days=15),W1+pd.Timedelta(days=15),color="#f0f0f0",lw=0,zorder=0)
	for rule in ["kn","p50"] if high else ["kn"]:
		sty=dict(lw=1.5,solid_capstyle="round") if rule=="kn" else dict(lw=1.3,ls=DASH)
		for fs,os_,col,ocol in [("forecast_without_warming","observed_without_warming",CCOL,CCOL),("forecast","observed",FCOL,OCOL)]:
			t=T[(T.region==reg)&(T.rule==rule)].sort_values("month")
			x,o=t[t.series==fs],t[t.series==os_]
			ax.plot(x.month,x.pct_reef_area,color=col,zorder=4 if fs=="forecast" else 3,**sty)
			#last observed month -> first forecast month in the observed colour (the forecast starts in the initialisation month)
			ax.plot(pd.concat([o.month,x.month.iloc[:1]]),np.r_[o.pct_reef_area.values,x.pct_reef_area.values[:1]],color=ocol,
				zorder=5 if fs=="forecast" else 3.5,**sty)
	txt=header(reg,high)
	ax.set_title(NAME[reg],loc="left",fontsize=8.5,fontweight="bold",pad=21 if "\n" in txt else 12)
	ax.text(0,1.03,txt,transform=ax.transAxes,fontsize=6.8,color="0.3")
	x0=X0[reg]
	ax.set_xlim(x0-pd.Timedelta(days=12),W1+pd.Timedelta(days=12))
	mm=pd.date_range(x0,W1,freq="MS")
	ax.set_xticks(mm)
	ax.set_xticklabels([(m.strftime("%b") + ("\n" + str(m.year) if m==x0 or m.month==2 else "")) if m.month in (8,11,2,5) else "" for m in mm])
	ax.set_ylim(-2,104)
	ax.set_yticks([0,25,50,75,100])
	if ylabel:
		ax.set_ylabel("Reefs at risk of\nsevere bleaching (%)")
	else:
		ax.set_yticklabels([])
	ax.tick_params(length=2.5,width=0.6,color="black")
	ax.spines[["top","right"]].set_visible(False)
	ax.spines[["left","bottom"]].set_linewidth(0.6)
	ax.grid(axis="y",color="0.75",lw=0.5,ls=(0,(3,3)),zorder=1)
LEGEND={False:[Line2D([],[],color=c,lw=1.5,label=l) for c,l in [(OCOL,"Observed"),(FCOL,"Forecast"),(CCOL,"Without global warming")]],
	True:[Line2D([],[],color=c,lw=w,ls=ls,label=l + r) for c,l in [(OCOL,"Observed"),(FCOL,"Forecast"),(CCOL,"Without global warming")]
		for w,ls,r in [(1.5,"-"," at risk"),(1.3,DASH," at high risk")]]}
LEG=dict(ncol=3,frameon=False,handlelength=2.4,columnspacing=1.6)
P_TITLE="Chance of severe bleaching (%)"
P_LAB=[str(b) for b in P_BOUNDS]

#### Composite and maps, with and without outlines ####
for draw in [False,True]:
	sx="_outlines" if draw else ""
	#composite, tuned k alone and with the 50% rule
	for high in [False,True]:
		fig=plt.figure(figsize=(WIDTH,5.0))
		axm,proj=map_axes(fig,[0.02,0.43,0.96,0.55],EXT_IP)
		norm=points(axm,inbox(MP[MP.region.isin(FOCUS)],EXT_IP),"likelihood_pct",P_CMAP,P_BOUNDS,1.6)
		colorbar(fig,[0.15,0.9,0.13,0.014],P_CMAP,norm,P_BOUNDS,P_TITLE,P_LAB)
		y,h,lead=(0.115,0.22,1.41) if high else (0.1,0.24,1.3)
		for k,reg in enumerate(FOCUS):
			pts=outline(axm,proj,reg,EXT_IP,draw)
			ax=fig.add_axes([0.07+k*0.315,y,0.26,h])
			ts_panel(ax,reg,k==0,high)
			top=ax.transAxes.transform((0.5,lead))
			xy=pts[np.argmin(((axm.transData.transform(pts)-top)**2).sum(1))]
			fig.add_artist(ConnectionPatch(xyA=(0.5,lead),coordsA=ax.transAxes,xyB=xy,coordsB=axm.transData,color="black",lw=0.6,zorder=10))
		fig.legend(handles=LEGEND[high],loc="lower center",bbox_to_anchor=(0.5,-0.035 if high else -0.005),**LEG)
		save(fig,"composite" + ("_high_risk" if high else "") + sx)
	#Indo-Pacific map alone
	fig=plt.figure(figsize=(WIDTH,3.0))
	axm,proj=map_axes(fig,[0,0,1,1],EXT_IP)
	norm=points(axm,inbox(MP[MP.region.isin(FOCUS)],EXT_IP),"likelihood_pct",P_CMAP,P_BOUNDS,1.6)
	for reg in FOCUS:
		outline(axm,proj,reg,EXT_IP,draw)
	colorbar(fig,[0.12,0.84,0.17,0.025],P_CMAP,norm,P_BOUNDS,P_TITLE,P_LAB)
	save(fig,"map_indopacific" + sx)
	#Caribbean: likelihood from the observed DHW of May-October 2026
	fig=plt.figure(figsize=(WIDTH*0.6,3.2))
	axm,proj=map_axes(fig,[0,0.14,1,0.86],EXT_CA)
	norm=points(axm,inbox(MO,EXT_CA),"likelihood_pct",P_CMAP,P_BOUNDS,4)
	outline(axm,proj,"Caribbean",EXT_CA,draw,min_area=0.3)
	colorbar(fig,[0.3,0.05,0.4,0.025],P_CMAP,norm,P_BOUNDS,"Chance of severe bleaching, May\u2013October 2026 (%)",P_LAB)
	save(fig,"map_caribbean_likelihood_observed2026" + sx)

#### Maps without current global warming (user 2026-12-08: maps alone, no outlines), same layout, colours and scale ####
CF="likelihood_without_warming_pct"
fig=plt.figure(figsize=(WIDTH,3.0))
axm,proj=map_axes(fig,[0,0,1,1],EXT_IP)
norm=points(axm,inbox(MP[MP.region.isin(FOCUS)],EXT_IP).sort_values(CF,kind="stable"),CF,P_CMAP,P_BOUNDS,1.6)
colorbar(fig,[0.12,0.84,0.17,0.025],P_CMAP,norm,P_BOUNDS,"Chance of severe bleaching\nwithout global warming (%)",P_LAB)
save(fig,"map_indopacific_without_warming")
fig=plt.figure(figsize=(WIDTH*0.6,3.2))
axm,proj=map_axes(fig,[0,0.14,1,0.86],EXT_CA)
norm=points(axm,inbox(MO,EXT_CA).sort_values(CF,kind="stable"),CF,P_CMAP,P_BOUNDS,4)
colorbar(fig,[0.3,0.05,0.4,0.025],P_CMAP,norm,P_BOUNDS,"Chance of severe bleaching without global warming, May\u2013Oct 2026 (%)",P_LAB)
save(fig,"map_caribbean_likelihood_observed2026_without_warming")

#### Time series, one file per province and version ####
for high in [False,True]:
	sx="_high_risk" if high else ""
	for reg in ALL:
		fig=plt.figure(figsize=(2.6,2.0))
		ts_panel(fig.add_axes([0.2,0.18,0.75,0.62]),reg,high=high)
		save(fig,"timeseries_" + reg + sx)
	fig=plt.figure(figsize=(5.5 if high else 4.5,0.45 if high else 0.3))
	fig.legend(handles=LEGEND[high],loc="center",**LEG)
	save(fig,"timeseries_legend" + sx)
