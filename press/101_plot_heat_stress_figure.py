import sys
import os
import glob
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

#Press version of Figure 1a (user 2026-12-09): % of coral reef area exposed to heat stress (DHW >= 4 degC-weeks), January 2015 to the end of
#the latest forecast. Plotted ONLY from press/<init>/data/heat_stress_timeseries.csv (written by 100_press_data.py); self-contained like 100.
#Simplified from Figure 1a: observed (black), every earlier initialisation as a hindcast in light grey (up to the last observed month, no
#colouring by lead), the latest initialisation (the forecast, November 2026 onwards for 2026-11) in tab:red, joined to the last observed month
#in the observed colour as in 100's time series. Legend "Observed heat", "Hindcast heat", "Forecast heat".
#Output: press/<init>/figures/heat_stress_timeseries.{svg,png}
#Usage (from any folder): python press/101_plot_heat_stress_figure.py [initialisation YYYY-MM, default the latest in press/]

HERE=os.path.dirname(os.path.abspath(__file__))
INIT=sys.argv[1] if len(sys.argv)>1 else sorted(os.path.basename(os.path.dirname(d)) for d in glob.glob(os.path.join(HERE,"20??-??","data")))[-1]
DATA=os.path.join(HERE,INIT,"data","")
OUT=os.path.join(HERE,INIT,"figures","")
os.makedirs(OUT,exist_ok=True)
WIDTH=183/25.4                          #183 mm (Nature double column)
OCOL,HCOL,FCOL="#1a1a1a","0.8","tab:red"
matplotlib.rcParams.update({"font.size":7.5,"axes.labelsize":7.5,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":7.5,
	"svg.fonttype":"none"})

D=pd.read_csv(DATA + "heat_stress_timeseries.csv",parse_dates=["month"])
O=D[D.series=="observed"].sort_values("month")
H=D[D.series=="hindcast"]
F=D[D.series=="forecast"].sort_values("month")

fig,ax=plt.subplots(figsize=(WIDTH/2,WIDTH/3))      #1.5:1, half width so the text stays readable (user 2026-12-09)
fig.subplots_adjust(left=0.08,right=0.98,top=0.93,bottom=0.07)
segs=[list(zip(mdates.date2num(d.month),d.pct_reef_area)) for _,d in H.sort_values("month").groupby("initialisation")]
ax.add_collection(LineCollection(segs,colors=HCOL,linewidths=0.6,zorder=2))
ax.plot(F.month,F.pct_reef_area,color=FCOL,lw=1.6,zorder=4,solid_capstyle="round")
#last observed month -> first forecast month in the observed colour
ax.plot(pd.concat([O.month,F.month.iloc[:1]]),list(O.pct_reef_area)+list(F.pct_reef_area.iloc[:1]),color=OCOL,lw=1.4,zorder=5,solid_capstyle="round")
ax.set_xlim(pd.Timestamp("2015-01-01")-pd.Timedelta(days=20),F.month.max()+pd.Timedelta(days=20))
ax.set_ylim(0,None)
ax.xaxis.set_major_locator(mdates.YearLocator(2,month=1,day=1))      #labels every other year, minor ticks every year
ax.xaxis.set_minor_locator(mdates.YearLocator())
ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
ax.set_ylabel("Reefs exposed to heat stress (%)")
ax.tick_params(length=2.5,width=0.6,color="black")
ax.tick_params(which="minor",length=1.5,width=0.5)
ax.spines[["top","right"]].set_visible(False)
ax.spines[["left","bottom"]].set_linewidth(0.6)
ax.grid(axis="y",color="0.75",lw=0.5,ls=(0,(3,3)),zorder=1)
ax.legend(handles=[Line2D([],[],color=c,lw=w,label=l) for c,w,l in [(OCOL,1.4,"Observed heat"),(HCOL,1.2,"Hindcast heat"),(FCOL,1.6,"Forecast heat")]],
	loc="lower center",bbox_to_anchor=(0.5,1.0),ncol=3,frameon=False,handlelength=1.8,columnspacing=1.0)
for ext in ["svg","png"]:
	fig.savefig(OUT + "heat_stress_timeseries." + ext,dpi=300,bbox_inches="tight")
print("Saved",OUT + "heat_stress_timeseries.{svg,png}")
