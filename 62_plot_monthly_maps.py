import os
import sys
import glob
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figstyle()
import matplotlib.colors as mcolors
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from impact import Impact
from PIL import Image,ImageDraw,ImageFont

#Monthly forecast maps for one initialization: rows = forecast lead months 2-7 (the first full forecast month onwards, as
#the forecast statistics; lead 1 is largely observed heat), columns = ensemble-median monthly maximum DHW (61) and
#heat-driven bleaching (zero-DHW baseline) of that DHW, impact model <spec> (impact.py; default coracle_v1 = the model of
#the current forecast products; v2_mixed = new baseline, preview). All forecast locations binned to 0.25 deg (median);
#map conventions and colour scales as 12_plot_maps.py.
#Usage: python 62_plot_monthly_maps.py <tag> [spec] -> figs/Nino_forecast/monthly_maps/monthly_maps_<tag>.png
#       (spec v2_mixed / v2_linear: figs/Nino_forecast/<spec>/monthly_maps_<tag>.png)
#       python 62_plot_monthly_maps.py gif [spec] -> monthly_maps_inits.gif in the same folder
#       (all initializations 2026-05 onwards, initialization month written above each frame, 1 s per frame, as 52)

args=sys.argv[1:]
SPEC=next((a for a in args if a in ("coracle_v1","v2_mixed","v2_linear")),"coracle_v1")
FIGDIR="figs/Nino_forecast/" + ("monthly_maps/" if SPEC=="coracle_v1" else SPEC + "/")
os.makedirs(FIGDIR,exist_ok=True)

if args[0]=="gif":
	files=sorted(glob.glob(FIGDIR + "monthly_maps_2026-*_dGMT2025_coraltemp.png"))
	font=ImageFont.truetype("DejaVuSans-Bold.ttf",40)
	frames=[]
	for f in files:
		im=Image.open(f).convert("RGB")
		im=im.resize((im.width//2,im.height//2),Image.LANCZOS)
		fr=Image.new("RGB",(im.width,im.height+70),"white")
		fr.paste(im,(0,70))
		init=pd.Period(os.path.basename(f).split("_")[2],"M").strftime("%B %Y")
		ImageDraw.Draw(fr).text((fr.width//2,35),"Initialization: " + init,fill="black",font=font,anchor="mm")
		frames.append(fr.quantize(colors=255,method=Image.MEDIANCUT))
	out=FIGDIR + "monthly_maps_inits.gif"
	frames[0].save(out,save_all=True,append_images=frames[1:],duration=1000,loop=0)
	print("Saved " + out + " (" + str(len(frames)) + " frames)")
	sys.exit()

tag=args[0]
M=pd.read_csv("data/monthly_maps/monthly_dhw_" + tag + ".csv.gz")
M=M[M.lead_month.between(2,7)]
#Forecast coral reef provinces only (user 2026-11-03)
from coracle_utils import forecast_cells
M=M[forecast_cells(M.coord_id.values,M.coord_id.map(pd.read_csv("data/location_regions.csv").set_index("coord_id").region).values)]
IM=Impact(SPEC)
M["bleach"]=np.clip(IM.bleach(M.dhw_median.values,IM.model_of(M.coord_id.values),M.abs_lat.values),0,100)
res=0.25
M["lat"]=np.floor(M.lat/res)*res+res/2
M["lon"]=np.floor(M.lon/res)*res+res/2
B=M.groupby(["lead_month","month","lat","lon"])[["dhw_median","bleach"]].median().reset_index()

proj=ccrs.EqualEarth(central_longitude=180)
data_crs=ccrs.PlateCarree()
def base_map(ax):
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
def scatter(ax,df,col,cmap,norm,s=0.5):
	df=df.sort_values(col)
	ax.scatter(df.lon,df.lat,c=cmap(norm(df[col].values)),s=s,lw=0,transform=data_crs,zorder=2)
dhw_bounds=[0,1,2,4,6,8,12,16,20]
dhw_cmap=mcolors.ListedColormap(plt.get_cmap("OrRd")(np.linspace(0.15,1,len(dhw_bounds))))
dhw_norm=mcolors.BoundaryNorm(dhw_bounds+[30],dhw_cmap.N)
bl_bounds=[0,2,5,10,20,30,40,50]
bl_cmap=mcolors.ListedColormap(plt.get_cmap("RdPu")(np.linspace(0.15,1,len(bl_bounds))))
bl_norm=mcolors.BoundaryNorm(bl_bounds+[100],bl_cmap.N)

months=B.drop_duplicates("lead_month").sort_values("lead_month")
fig,axs=plt.subplots(6,2,figsize=(WIDTH,8.2),subplot_kw={"projection":proj},layout="constrained")
for r,(l,mo) in enumerate(zip(months.lead_month,months.month)):
	d=B[B.lead_month==l]
	for c,(col,cmap,norm) in enumerate([("dhw_median",dhw_cmap,dhw_norm),("bleach",bl_cmap,bl_norm)]):
		ax=axs[r,c]
		base_map(ax)
		scatter(ax,d,col,cmap,norm)
	axs[r,0].text(-0.02,0.5,pd.Period(mo,"M").strftime("%b %Y"),transform=axs[r,0].transAxes,rotation=90,va="center",ha="right",fontsize=7)
for c,(cmap,norm,bounds,lab) in enumerate([(dhw_cmap,dhw_norm,dhw_bounds,"Monthly maximum DHW (°C-weeks), ensemble median"),
		(bl_cmap,bl_norm,bl_bounds,"Heat-driven bleaching (%)")]):
	cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=norm),ax=axs[:,c],orientation="horizontal",fraction=0.025,pad=0.01,aspect=30,shrink=0.8)
	cb.set_ticks(bounds)
	cb.set_label(lab)
out=FIGDIR + "monthly_maps_" + tag + ".png"
fig.savefig(out,dpi=300)
print("Saved " + out)
