import sys
import os
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.path as mpath
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import shapely
from coracle_utils import LATEST_INIT
from skillplots import rlab
from impact import Impact

#Press-release figures (user 2026-11-14; layout after Figure 2 of the Climate Impact Lab El Nino report, Sept 2026): severe bleaching
#(heat-driven bleaching >= 30%) forecast over the next six months. Since 2026-11-30 (user, for the graphic designer) every element is
#also saved on its own, as .svg (editable text, svg.fonttype none) with a .png preview, in figs/Nino_forecast/<spec>/press/<init>/:
# composite[_outlines]      map of the Western Indian Ocean - Coral Triangle - GBR with the three pop-out time series (as before)
# map_indopacific[_outlines]                       that map alone
# map_caribbean_forecast[_outlines]                the Caribbean (not the whole Tropical Atlantic province) alone, same quantity
# map_caribbean_observed2026[_outlines]            the Caribbean: heat-driven bleaching (%) predicted at each reef location from its
#                                                  peak observed monthly DHW of the 2026 summer season (May-October 2026, 88's file;
#                                                  impact.py, central parameters of the province model)
# timeseries_<province>     one time series per forecast province (incl. Tropical Atlantic and NW Pacific); timeseries_legend
#Map quantity: probability of bleaching >= 30% at any time in lead months 2-7 (19 P_Bleaching30_fact over the 1000 realisations; 0.25 deg
#medians; OrRd), colour bar "Likelihood of severe bleaching (%)". Only reefs with a forecast are drawn (user 2026-11-30: no "other reefs").
#_outlines: with the coral reef province outlines (smoothed envelope of all reef locations of each province: 2 deg buffer, 6 deg closing;
#Coral Triangle minus its neighbours, user 2026-11-14; Caribbean map: 0.6 deg buffer, 1.5 deg closing of the reefs in the map box); the composite's leader lines point to the outline either way.
#Time series (user 2026-11-30): 50% rule only (19 rule p50: % of reef area where >= 50% of the realisations reach bleaching >= 30%),
#forecast (red) and counterfactual forecast without current warming (blue) of the latest initialisation; observed August-October 2026
#(black) and counterfactual observed (blue; 99, same rule on observed DHW); the segment from the last observed month to the first
#forecast month is drawn in the observed colour (the forecast starts in the initialisation month). Header "Up to X% of reefs (Y% without
#warming)" = peaks of the forecast / counterfactual forecast. Percentages of coral reef area (Allen Coral Atlas Coral/Algae weights).
#The global variant of 2026-11-26 was replaced by the separate Caribbean maps (user 2026-11-30).
#Usage: python 100_plot_press_figure.py [tag, default <LATEST_INIT>_dGMT2025_coraltemp] [spec, default v2_mixed]

tag=next((a for a in sys.argv[1:] if a.startswith("20")),LATEST_INIT + "_dGMT2025_coraltemp")
SPEC=next((a for a in sys.argv[1:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
OUT="figs/Nino_forecast/" + SPEC + "/press/" + tag[:7] + "/"
os.makedirs(OUT,exist_ok=True)
FOCUS=["Western_Indian_Ocean","Coral_Triangle","GBR"]
ALL=FOCUS+["Caribbean","NW_Pacific"]
BUF,CLOSE=2,6
EXT_IP=[-20,165,-36,26]                 #Indo-Pacific map (West Africa - GBR)
EXT_CA=[-98,-58,8,31]                   #Caribbean incl. the Gulf of Mexico, Florida and the Bahamas
FCOL="#d62828"
CCOL="#2a78d6"
OCOL="#1a1a1a"
RULE="p50"
matplotlib.rcParams.update({"font.size":7.5,"axes.labelsize":7.5,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7.5,
	"svg.fonttype":"none"})
res=0.25

def save(fig,name,pdf=False):
	for ext in ["svg","png"]+(["pdf"] if pdf else []):
		fig.savefig(OUT + name + "." + ext,dpi=300,bbox_inches="tight")
	plt.close(fig)
	print("Saved",OUT + name + ".{svg,png}")

#### Data ####
P=pd.read_csv("data/pixel_metrics_" + tag + "_" + SPEC + ".csv")
P=P[P.valid_Bleaching30]
P["lat"]=np.floor(P.lat/res)*res+res/2
P["lon"]=np.floor(P.lon/res)*res+res/2
MP=P.groupby(["region","lat","lon"]).P_Bleaching30_fact.median().reset_index().sort_values("P_Bleaching30_fact")
#Observed 2026 summer season: peak monthly DHW May-October 2026 per location -> heat-driven bleaching (central parameters)
X=pd.read_parquet("data/obs_dhw_nino_windows.parquet")
X=X[(X.month>="2026-05-01")&(X.month<="2026-10-01")]
LA=pd.read_csv("data/location_regions.csv")
pk=X.groupby("coord_id").dhw.max()
OB=LA[LA.region=="Caribbean"].set_index("coord_id").join(pk.rename("peak"),how="inner").dropna(subset=["peak"])
OB["bleach"]=np.clip(Impact(SPEC).bleach(OB.peak.values,np.full(len(OB),"Caribbean")),0,100)
OB["lat"]=np.floor(OB.lat/res)*res+res/2
OB["lon"]=np.floor(OB.lon/res)*res+res/2
MO=OB.groupby(["lat","lon"]).bleach.median().reset_index().sort_values("bleach")
print("Caribbean 2026 observed peak DHW: median",round(OB.peak.median(),1),"; % of locations with predicted bleaching >= 30%:",round(100*(OB.bleach>=30).mean(),1))
#Time series
T=pd.read_csv("data/region_timeseries_pixels_" + tag + "_" + SPEC + ".csv",parse_dates=["month"])
T=T[(T.variable=="Bleaching")&(T.threshold==30)&(T.rule==RULE)]
O=pd.read_csv("data/obs_cf_2026_" + SPEC + ".csv",parse_dates=["month"])
O=O[(O.variable=="Bleaching")&(O.threshold==30)&(O.rule==RULE)]
X0=pd.Timestamp("2026-08-01")
O=O[O.month>=X0]
W0,W1=T.month.min(),T.month.max()

#### Map helpers ####
P_BOUNDS=[0,0.2,0.4,0.6,0.8,1.0]
P_CMAP=mcolors.ListedColormap(plt.get_cmap("OrRd")(np.linspace(0.2,1,len(P_BOUNDS)-1)))
B_BOUNDS=[0,10,20,30,40,50,60]
B_CMAP=mcolors.ListedColormap(plt.get_cmap("RdPu")(np.linspace(0.15,1,len(B_BOUNDS))))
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
	cax.set_title(title,fontsize=7,loc="left",pad=3)
def envelope(reg,buf=BUF,close=CLOSE,ext=None):
	x=LA[LA.region==reg]
	if ext is not None:
		x=inbox(x,ext)
	p=np.unique(np.round(np.c_[x.lon,x.lat]*2)/2,axis=0)       #0.5 deg grid first (fast)
	return shapely.union_all(shapely.buffer(shapely.points(p),buf,quad_segs=4)).buffer(close).buffer(-close).simplify(0.05 if ext else 0.2)
ENV={reg:envelope(reg) for reg in FOCUS}
#Caribbean map: tighter envelope of the reefs in the map box only (the global smoothing spans the whole Gulf at this scale)
ENV["Caribbean"]=envelope("Caribbean",0.6,1.5,EXT_CA)
#Coral Triangle minus its neighbours, so outlines meet instead of crossing (Torres Strait, Andaman Sea / Bay of Bengal)
ENV["Coral_Triangle"]=ENV["Coral_Triangle"].difference(shapely.union_all([ENV["GBR"],ENV["Western_Indian_Ocean"]]))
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
def ts_panel(ax,reg,ylabel=True):
	ax.axvspan(W0-pd.Timedelta(days=15),W1+pd.Timedelta(days=15),color="#f0f0f0",lw=0,zorder=0)
	for sc,col,ocol in [("cf",CCOL,CCOL),("fact",FCOL,OCOL)]:
		x=T[(T.region==reg)&(T.scenario==sc)].sort_values("month")
		o=O[(O.region==reg)&(O.scenario==sc)].sort_values("month")
		ax.plot(x.month,x["median"],color=col,lw=1.5,solid_capstyle="round",zorder=4 if sc=="fact" else 3)
		#last observed month -> first forecast month in the observed colour (the forecast starts in the initialisation month)
		ax.plot(pd.concat([o.month,x.month.iloc[:1]]),np.r_[o.pct.values,x["median"].values[:1]],color=ocol,lw=1.5,solid_capstyle="round",
			zorder=5 if sc=="fact" else 3.5)
	f=T[(T.region==reg)&(T.scenario=="fact")]["median"].max()
	c=T[(T.region==reg)&(T.scenario=="cf")]["median"].max()
	ax.set_title(rlab[reg],loc="left",fontsize=8.5,fontweight="bold",pad=12)
	ax.text(0,1.03,"Up to " + str(int(round(f))) + "% of reefs (" + str(int(round(c))) + "% without warming)",transform=ax.transAxes,fontsize=6.8,color="0.3")
	ax.set_xlim(X0-pd.Timedelta(days=12),W1+pd.Timedelta(days=12))
	mm=pd.date_range(X0,W1,freq="MS")
	ax.set_xticks(mm)
	ax.set_xticklabels([(m.strftime("%b") + ("\n" + str(m.year) if m.month in (8,2) else "")) if m.month in (8,11,2,5) else "" for m in mm])
	ax.set_ylim(-2,104)
	ax.set_yticks([0,25,50,75,100])
	if ylabel:
		ax.set_ylabel("Reefs with severe bleaching (%)")
	else:
		ax.set_yticklabels([])
	ax.tick_params(length=2.5,width=0.6,color="black")
	ax.spines[["top","right"]].set_visible(False)
	ax.spines[["left","bottom"]].set_linewidth(0.6)
	ax.grid(axis="y",color="0.75",lw=0.5,ls=(0,(3,3)),zorder=1)
LEGEND=[Line2D([],[],color=OCOL,lw=1.5,label="Observed"),Line2D([],[],color=FCOL,lw=1.5,label="Forecast"),
	Line2D([],[],color=CCOL,lw=1.5,label="Without global warming")]
P_TITLE="Likelihood of severe bleaching (%)"
P_LAB=["0","20","40","60","80","100"]

#### Composite and maps, with and without outlines ####
for draw in [False,True]:
	sx="_outlines" if draw else ""
	#composite
	fig=plt.figure(figsize=(WIDTH,5.0))
	axm,proj=map_axes(fig,[0.02,0.43,0.96,0.55],EXT_IP)
	norm=points(axm,inbox(MP[MP.region.isin(FOCUS)],EXT_IP),"P_Bleaching30_fact",P_CMAP,P_BOUNDS,1.6)
	colorbar(fig,[0.112,0.9,0.13,0.014],P_CMAP,norm,P_BOUNDS,P_TITLE,P_LAB)
	for k,reg in enumerate(FOCUS):
		pts=outline(axm,proj,reg,EXT_IP,draw)
		ax=fig.add_axes([0.07+k*0.315,0.1,0.26,0.24])
		ts_panel(ax,reg,k==0)
		top=ax.transAxes.transform((0.5,1.3))
		xy=pts[np.argmin(((axm.transData.transform(pts)-top)**2).sum(1))]
		fig.add_artist(ConnectionPatch(xyA=(0.5,1.3),coordsA=ax.transAxes,xyB=xy,coordsB=axm.transData,color="black",lw=0.6,zorder=10))
	fig.legend(handles=LEGEND,loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(0.5,-0.005),handlelength=2.2,columnspacing=1.6)
	save(fig,"composite" + sx,pdf=True)
	#Indo-Pacific map alone
	fig=plt.figure(figsize=(WIDTH,3.0))
	axm,proj=map_axes(fig,[0,0,1,1],EXT_IP)
	norm=points(axm,inbox(MP[MP.region.isin(FOCUS)],EXT_IP),"P_Bleaching30_fact",P_CMAP,P_BOUNDS,1.6)
	for reg in FOCUS:
		outline(axm,proj,reg,EXT_IP,draw)
	colorbar(fig,[0.09,0.84,0.17,0.025],P_CMAP,norm,P_BOUNDS,P_TITLE,P_LAB)
	save(fig,"map_indopacific" + sx)
	#Caribbean: forecast probability and observed 2026 bleaching
	for name,D,col,cmap,bounds,title,lab,ext_ in [
			("map_caribbean_forecast",MP[MP.region=="Caribbean"],"P_Bleaching30_fact",P_CMAP,P_BOUNDS,P_TITLE,P_LAB,False),
			("map_caribbean_observed2026",MO,"bleach",B_CMAP,B_BOUNDS,"Estimated bleaching in 2026 (% of corals)",None,True)]:
		fig=plt.figure(figsize=(WIDTH*0.6,3.2))
		axm,proj=map_axes(fig,[0,0.14,1,0.86],EXT_CA)
		norm=points(axm,inbox(D,EXT_CA),col,cmap,bounds,4,extend=ext_)
		outline(axm,proj,"Caribbean",EXT_CA,draw,min_area=0.3)
		colorbar(fig,[0.3,0.05,0.4,0.025],cmap,norm,bounds,title,lab,extend=ext_)
		save(fig,name + sx)

#### Time series, one file per province ####
for reg in ALL:
	fig=plt.figure(figsize=(2.6,2.0))
	ts_panel(fig.add_axes([0.2,0.18,0.75,0.62]),reg)
	save(fig,"timeseries_" + reg)
fig=plt.figure(figsize=(4.5,0.3))
fig.legend(handles=LEGEND,loc="center",ncol=3,frameon=False,handlelength=2.2,columnspacing=1.6)
save(fig,"timeseries_legend")
