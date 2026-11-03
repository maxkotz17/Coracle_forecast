import numpy as np
import pandas as pd

#Shared panels for the forecast-skill figures (28, 33, 34)

leads=np.arange(1,8)
#x position of the observed-DHW benchmark
xo=-0.6

#Regions with enough surveys for per-region bleaching ROC (31_bleaching_roc_pooled.py)
#Forecast regions = coral reef provinces (63, 70; user 2026-10-30), Tropical Eastern Pacific (no bleaching model) not shown;
#colours as 68_plot_binned_linear_sigmoid.py
regions=["GBR","Caribbean","NW_Pacific","Coral_Triangle_S","Coral_Triangle_NE","SW_Pacific","Western_Indian_Ocean","Red_Sea"]
rlab={"Caribbean":"Tropical Atlantic","Western_Indian_Ocean":"Western Indian Ocean","Coral_Triangle_S":"S. Coral Triangle",
	"Coral_Triangle_NE":"N. & E. Coral Triangle","GBR":"Great Barrier Reef","SW_Pacific":"SW Pacific & E Indo-Pacific",
	"NW_Pacific":"NW Pacific","Red_Sea":"Red Sea & Arabia"}
rcol={"GBR":"#e87ba4","Caribbean":"#2a78d6","NW_Pacific":"#8c6d31","Coral_Triangle_S":"#c4501c","Coral_Triangle_NE":"#f2a46b",
	"SW_Pacific":"#6250d6","Western_Indian_Ocean":"#1baf7a","Red_Sea":"#d4a017"}
#Coral reef provinces with a bleaching model (all except the Tropical Eastern Pacific; Red Sea & Arabia and SW Pacific &
#E Indo-Pacific included again 2026-11-03, impact.NO_BLEACHING)
bleach_regions=["GBR","Caribbean","NW_Pacific","Coral_Triangle_S","Coral_Triangle_NE","Western_Indian_Ocean","SW_Pacific","Red_Sea"]

def roc_panel(ax,series,ylabel,with_obs=True,ref=0.5):
	"""series: list of (label, colour, clim AUC, obs (auc,lo,hi) or None, leads DataFrame with auc/lo/hi).
	Also used for other scores (columns renamed to auc/auc_lo/auc_hi); ref = no-skill line.
	Climatological reference as a dashed line; observed points offset slightly per series so they do not overlap."""
	n=len(series)
	for j,(lab,col,clim,obs,d) in enumerate(series):
		dx=(j-(n-1)/2)*0.12
		ax.axhline(clim,color=col,lw=0.8,ls="--",zorder=0)
		if obs is not None:
			ax.errorbar([xo+dx],[obs[0]],yerr=[[obs[0]-obs[1]],[obs[2]-obs[0]]],fmt="o",color=col,ms=3,elinewidth=0.9)
		ax.fill_between(leads,d.auc_lo,d.auc_hi,color=col,alpha=0.1,lw=0)
		ax.plot(leads,d.auc,color=col,lw=1.3,marker="o",ms=2.5,label=lab)
		#Optional boolean column "sig": hollow markers where not significant
		if "sig" in d.columns:
			ns=~d.sig.values.astype(bool)
			ax.plot(np.asarray(leads)[ns],d.auc.values[ns],ls="",marker="o",ms=2.5,mfc="white",mec=col,mew=0.8,zorder=4)
	#No-skill / unbiased reference (None: none)
	if ref is not None:
		ax.axhline(ref,color="0.6",lw=0.6,ls=":")
	if with_obs:
		ax.axvline(0.2,color="0.85",lw=0.6)
		ax.set_xticks([xo]+list(leads))
		ax.set_xticklabels(["Obs."]+[str(l) for l in leads])
		ax.set_xlim(xo-0.6,7.4)
	else:
		ax.set_xticks(leads)
		ax.set_xlim(0.6,7.4)
	ax.set_xlabel("Forecast lead month")
	ax.set_ylabel(ylabel)

def region_roc_series(Br):
	"""roc_panel series per region from bleaching_roc_by_region[_regional].csv (lead -1 = clim, 0 = obs)."""
	series=[]
	for k in regions:
		d=Br[Br.region==k].set_index("lead")
		series.append((rlab[k],rcol[k],d.loc[-1,"auc"],tuple(d.loc[0,["auc","auc_lo","auc_hi"]]),d.loc[1:7]))
	return series

def r2_panels(axs):
	"""Within R² and DHW coefficient of the global impact model refitted with observed (black) or forecast DHW by
	lead (27_bleaching_r2.R); dashed = observed value."""
	R=pd.read_csv("model_outputs/bleaching_r2_forecast.csv").set_index("dhw")
	R=R.loc[["obs_cell"] + ["lead" + str(l) for l in leads]]
	xpos=np.array([xo]+list(leads),dtype=float)
	col=["k"] + ["tab:red"]*7
	for ax,(m,lo,hi,ylabel) in zip(axs,[("r2_within","r2_within_lo","r2_within_hi","Within R²"),
			("slope_med_lat","slope_conley_lo","slope_conley_hi","DHW coefficient (% per °C-week)")]):
		ax.errorbar(xpos,R[m],yerr=[R[m]-R[lo],R[hi]-R[m]],fmt="none",ecolor=col,elinewidth=1.2,capsize=0)
		ax.scatter(xpos,R[m],c=col,s=14,zorder=3)
		ax.axhline(R.loc["obs_cell",m],color="0.6",lw=0.6,ls="--",zorder=0)
		ax.set_ylabel(ylabel)
		ax.set_ylim(bottom=0)
		ax.axvline(0.2,color="0.85",lw=0.6)
		ax.set_xticks(xpos)
		ax.set_xticklabels(["Obs."] + [str(l) for l in leads])
		ax.set_xlim(xo-0.6,7.4)
		ax.set_xlabel("Forecast lead month")

def yesno_metrics(h,m,fa,cn):
	"""Yes/no verification scores from contingency counts (scalars or arrays): hit rate H, false alarm ratio,
	false alarm rate F, frequency bias, Peirce skill score (H - F) and the Symmetric Extremal Dependence Index
	(SEDI; Ferro and Stephenson 2011), undefined where H or F is 0 or 1."""
	with np.errstate(divide="ignore",invalid="ignore"):
		H=h/(h+m)
		F=fa/(fa+cn)
		lH,lF,l1H,l1F=np.log(H),np.log(F),np.log(1-H),np.log(1-F)
		sedi=(lF-lH-l1F+l1H)/(lF+lH+l1F+l1H)
		return {"hit_rate":H,"false_alarm_ratio":fa/(h+fa),"false_alarm_rate":F,"freq_bias":(h+fa)/(h+m),
			"peirce":H-F,"sedi":np.where(np.isfinite(sedi),sedi,np.nan)}
