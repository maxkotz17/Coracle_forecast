import sys
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from coracle_utils import FORECAST_PROVINCES,NINO_INITS,reef_weights,forecast_cells,provinces_for
from skillplots import rlab
from impact import Impact
apply_figstyle()

#Forecast of the 2026/27 El Nino against the observed development of earlier events (user 2026-11-05): the forecasts of all
#initialisations from May 2026 (19's regional time series, as 85, forecast only: counterfactuals dropped for readability)
#overlaid on one May - April axis with the observed series of past El Nino onsets (default 2015/16 and 2023/24, the El Nino build-ups; user 2026-11-05: 2024/25 dropped) and the
#observed months of 2026 so far. Style (user 2026-11-05): all forecasts one red (initialisations told apart by their
#position, dot = first month), all observed series dashed. Observed: % of forecast locations with observed monthly DHW (CoralTemp, 88) >= 4 (8), and
#with heat-driven bleaching >= 10% (30%) predicted from the observed DHW by the province impact models (impact.py, full
#fit; 1000 parameter draws as 19, rng 42; a location counts when the fraction of draws reaching the threshold is >= the k
#tuned per province on observed DHW (41 allyears, lead 0) for rule k, or >= 0.5 for rule p50). Same locations and
#denominators as 19 (forecast coral reef provinces; bleaching: locations with a model); % of coral reef area (Allen Coral Atlas
#Coral/Algae, coracle_utils.reef_weights; user 2026-11-26), as 19.
#2026-12-06 (user, as 19): forecast cells with Coral/Algae; k tuned at each threshold (no nested kn); bleaching >= 30% without the NW Pacific, Global = % of all five provinces.
#Usage: python 89_plot_nino_comparison.py [spec, default v2_mixed] [rule=k|p50] [high] [years=2015,2023]
#-> figs/Nino_forecast/<spec>/nino_comparison_<rule>[_high].png, data/obs_nino_region_timeseries_<spec>.csv

SPEC=next((a for a in sys.argv[1:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
RULE=next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("rule=")),"k")
HIGH="high" in sys.argv[1:]
YEARS=[int(y) for y in next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("years=")),"2015,2023").split(",")]
TD,TB=(8,30) if HIGH else (4,10)
N_REAL=1000

#### Forecasts (19), as 85 ####
inits=pd.PeriodIndex(NINO_INITS,freq="M")
T=pd.concat([pd.read_csv("data/region_timeseries_pixels_" + str(i) + "_dGMT2025_coraltemp_" + SPEC + ".csv",parse_dates=["month"]).assign(init=i)
	for i in inits])
T=T[(T.rule==RULE)&(T.scenario=="fact")]

#### Observed series ####
X=pd.read_parquet("data/obs_dhw_nino_windows.parquet")
reg=pd.read_csv("data/location_regions.csv").set_index("coord_id").region
X["region"]=X.coord_id.map(reg)
X=X[forecast_cells(X.coord_id.values,X.region.values)]
IM=Impact(SPEC)
eps=IM.draws(N_REAL,np.random.default_rng(42))
K=pd.read_csv("model_outputs/" + SPEC + "/" + ("" if TB==10 else "t" + str(TB) + "/") + "bleaching_agreement_k_regional_allyears.csv").set_index(["group","lead"]).k.xs(0,level="lead")
W=X.pivot(index="coord_id",columns="month",values="dhw")
locs=W.index.values
region=reg.loc[locs].values
w=reef_weights(locs)
models=IM.model_of(locs)
kk=pd.Series(models).map(K).values.astype(float) if RULE=="k" else np.full(len(locs),0.5)
rows=[]
for mo in W.columns:
	d=W[mo].values
	ok=np.isfinite(d)
	B=IM.bleach(np.broadcast_to(np.nan_to_num(d)[:,None],(len(d),N_REAL)),models,eps=eps)
	B=np.clip(B,0,100)
	yes_b=((B>=TB).mean(1)>=kk)&ok&np.isin(region,provinces_for("Bleaching",TB))
	yes_d=(d>=TD)&ok
	hasm=models!="None"
	for r in ["Global"]+FORECAST_PROVINCES:
		s=np.ones(len(locs),bool) if r=="Global" else region==r
		rows.append(dict(region=r,month=mo,variable="DHW",threshold=TD,nlocations=s.sum(),pct=100*yes_d[s]@w[s]/w[s].sum()))
		if r!="Global" and r not in provinces_for("Bleaching",TB):
			continue
		rows.append(dict(region=r,month=mo,variable="Bleaching",threshold=TB,nlocations=(s&hasm).sum(),pct=100*yes_b[s&hasm]@w[s&hasm]/w[s&hasm].sum()))
O=pd.DataFrame(rows)
O["start"]=O.month.dt.year-(O.month.dt.month<5)
O.to_csv("data/obs_nino_region_timeseries_" + SPEC + "_" + RULE + ("_high" if HIGH else "") + ".csv",index=False)
#Denominators as in 19
chk=T[(T.lead_month==1)&(((T.variable=="DHW")&(T.threshold==TD))|((T.variable=="Bleaching")&(T.threshold==TB)))].groupby(["region","variable"]).nlocations.first()
for (r,v),n in chk.items():
	no=O[(O.region==r)&(O.variable==v)].nlocations.iloc[0]
	if no!=n:
		print("Warning: locations",r,v,"observed",no,"forecast",n)

def to_axis(m,start):
	"""Month m of the window starting May of `start` on the 2026/27 axis."""
	return m+pd.DateOffset(years=2026-start)

cmap=plt.get_cmap("plasma")
FCOL="#d62728"
icol={i:FCOL for i in inits}
OCOL={1997:"#8c6d31",2009:"#7f7f7f",2015:"#1a9850",2023:"#2a78d6",2024:"#a6611a",2026:"0.15"}
regions=["Global"]+list(FORECAST_PROVINCES)
lab=dict(rlab,Global="Global")
obs_years=YEARS+[2026]

def panel(ax,var,thr,reg):
	d=T[(T.variable==var)&(T.threshold==thr)&(T.region==reg)]
	for i in inits:
		x=d[d.init==i].sort_values("month")
		ax.plot(x.month,x["median"],color=icol[i],lw=1.0,alpha=0.85)
		x=x[x.lead_month==1]
		ax.plot(x.month,x["median"],"o",color=icol[i],ms=2,mew=0)
	o=O[(O.variable==var)&(O.region==reg)]
	for y in obs_years:
		x=o[o.start==y].sort_values("month")
		ax.plot(to_axis(x.month,y),x.pct,color=OCOL[y],lw=1.5,ls=(0,(3,1.5)) if y!=2026 else (0,(1,1)),zorder=4)
	ax.set_xlim(pd.Timestamp("2026-04-15"),pd.Timestamp("2027-05-20"))     #to the last month of the 2026-11 init
	ax.set_xticks(pd.date_range("2026-05-01","2027-04-01",freq="3MS"))
	ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b"))
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.9",lw=0.5)
	return d.nlocations.iloc[0] if len(d) else 0

nrow=int(np.ceil((len(regions)-1)/2))
fig=plt.figure(figsize=(WIDTH,2.3+1.55*nrow))
outer=gridspec.GridSpec(1,2,figure=fig,wspace=0.18,left=0.08,right=0.99,top=0.97,bottom=0.1)
letters=iter("abcdefghijklmnopqrstuvwxyz")
axes={}
for h,(var,thr,ylab) in enumerate([("DHW",TD,"Reef area with DHW ≥ " + str(TD) + " (%)"),
		("Bleaching",TB,"Reef area with bleaching ≥ " + str(TB) + "% (%)")]):
	inner=gridspec.GridSpecFromSubplotSpec(1+nrow,2,subplot_spec=outer[h],height_ratios=[1.5]+[1]*nrow,hspace=0.35,wspace=0.12)
	ax=fig.add_subplot(inner[0,:])
	n=panel(ax,var,thr,"Global")
	ax.set_ylim(-3,103)
	ax.set_ylabel(ylab)
	ax.text(0.02,0.95,"Global (n=" + format(int(n),",") + ")",transform=ax.transAxes,va="top")
	axes[(var,"Global")]=ax
	for k,reg in enumerate(regions[1:]):
		if reg not in provinces_for(var,thr):       #no severe-bleaching forecast in the NW Pacific (user 2026-12-06)
			continue
		ax=fig.add_subplot(inner[1+k//2,k%2],sharex=axes[(var,"Global")])
		n=panel(ax,var,thr,reg)
		ax.set_ylim(-3,140)
		ax.set_yticks([0,25,50,75,100])
		ax.text(0.03,0.97,lab[reg] + "\n(n=" + format(int(n),",") + ")",transform=ax.transAxes,va="top")
		if k%2==1:
			ax.tick_params(labelleft=False)
		if k+2<len(regions)-1:
			ax.tick_params(labelbottom=False)
		axes[(var,reg)]=ax
order=[("DHW","Global"),("Bleaching","Global")]+[("DHW",r) for r in regions[1:]]+[("Bleaching",r) for r in regions[1:]]
for key in [k_ for k_ in order if k_ in axes]:
	axes[key].text(-0.02,1.03,next(letters),transform=axes[key].transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h=[Line2D([],[],color=FCOL,lw=1.0,marker="o",ms=2.5,label="Forecast 2026/27 (initialisations " + inits[0].strftime("%b") + "–" + inits[-1].strftime("%b %Y") + ")")]
h+=[Line2D([],[],color=OCOL[y],lw=1.5,ls=(0,(3,1.5)) if y!=2026 else (0,(1,1)),
	label="Observed " + str(y) + "/" + str(y+1)[2:] + ("" if y!=2026 else " so far")) for y in obs_years]
fig.legend(handles=h,loc="lower center",ncol=len(h),frameon=False,bbox_to_anchor=(0.5,0.0),handlelength=2.4,columnspacing=1.2)
fn="figs/Nino_forecast/" + SPEC + "/nino_comparison_" + RULE + ("_high" if HIGH else "") + ".png"
fig.savefig(fn,dpi=300,bbox_inches="tight")
print("Saved",fn)
pd.set_option("display.width",200)
O["m"]=O.month.dt.strftime("%b")
print(O[O.region=="Global"].pivot_table(index=["variable","start"],columns="m",values="pct",sort=False).round(0).to_string())
