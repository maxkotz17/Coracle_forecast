import os
import sys
import subprocess
import numpy as np
import pandas as pd
from coracle_utils import FORECAST_PROVINCES,LATEST_INIT,reef_weights,provinces_for
from skillplots import rlab

#Forecast exposure table (user 2026-11-04): % of forecast reef locations where DHW >= 4 / >= 8 and heat-driven bleaching
#>= 10% / >= 30% is reached at any time in the forecast window (peak over lead months 2-7, the stats window of 19), in the
#forecast (factual) and the counterfactual without current warming, globally and per coral reef province; both forecast
#products: tuned k (exposed_*) and 50% rule (exposed_*_50). Denominator: all forecast locations of the province (bleaching
#thresholds nested). Input: 19's data/pixel_metrics_<tag>_<spec>.csv and forecast_stats (window label).
#Output: tables/forecast_exposure_<init>_<spec>.{tex,pdf,jpg}, model_outputs/<spec>/forecast_exposure_<init>.csv.
#All reef locations (user 2026-11-09): extra row beneath Global with the same exposed locations as % of ALL 74,338 forecast
#reef locations (data/location_regions.csv), i.e. counting the provinces without a forecast (Tropical Eastern Pacific: too
#few bleaching surveys; Red Sea & Arabia: no bleaching response; Central Pacific: no bleaching skill above the climatology;
#rows "not forecast" with their location counts) and the 1,274 locations with CoralTemp gaps as not exposed; product
#"<k|p50>_all" in the csv.
#Weights (user 2026-11-26, as the Coracle attribution): % of coral reef AREA (Allen Coral Atlas Coral/Algae, coracle_utils.reef_weights),
#numbers in brackets = locations; "All reef locations" = % of the Coral/Algae area of all 74,338 locations.
#2026-12-06 (user): forecast cells with Coral/Algae (19); k tuned at each threshold; no bleaching >= 30% forecast in the NW Pacific (dash), which counts as not severely bleached in
#Global = % of the reef area of all five forecast provinces (the percentages quoted in the paper); location numbers = cells with Coral/Algae.
#Usage: python 83_forecast_exposure_table.py [init, default coracle_utils.LATEST_INIT] [spec, default v2_mixed]

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
SPEC=sys.argv[2] if len(sys.argv)>2 else "v2_mixed"
tag=INIT + "_dGMT2025_coraltemp"
M=pd.read_csv("data/pixel_metrics_" + tag + "_" + SPEC + ".csv")
window=pd.read_csv("data/forecast_stats_pixels_" + tag + "_leads2-7_" + SPEC + ".csv").window.iloc[0]
METRICS=[("DHW4","DHW $\\geq$ 4"),("DHW8","DHW $\\geq$ 8"),("Bleaching10","Bleaching $\\geq$ 10\\%"),("Bleaching30","Bleaching $\\geq$ 30\\%")]
PRODUCTS=[("k",""),("p50","_50")]
LR=pd.read_csv("data/location_regions.csv",usecols=["coord_id","region"])
LR=LR[reef_weights(LR.coord_id.values)>0]
NALL=len(LR)
W=reef_weights(M.coord_id.values)
WALL=reef_weights(LR.coord_id.values).sum()
NOT_FORECAST=[("Tropical_Eastern_Pacific","too few bleaching surveys"),("Red_Sea","no bleaching response"),
	("Central_Pacific","no bleaching skill above climatology")]
groups=[(r,M.region==r) for r in FORECAST_PROVINCES]+[("Global",np.ones(len(M),bool))]
rows=[]
for prod,sx in PRODUCTS:
	for g,m in groups:
		d=dict(product=prod,region=g,n=int(m.sum()),area_km2=W[m].sum())
		for k,_ in METRICS:
			for s in ["fact","cf"]:
				if k=="Bleaching30" and g!="Global" and g not in provinces_for("Bleaching",30):
					d[k + "_" + s]=np.nan
					continue
				d[k + "_" + s]=100*W[m]@M.loc[m,"exposed_" + k + "_" + s + sx].astype(float).values/W[m].sum()
		rows.append(d)
	X=rows[-1]
	rows.append(dict(product=prod + "_all",region="All reef locations",n=NALL,area_km2=WALL,**{c:v*X["area_km2"]/WALL for c,v in X.items() if c.endswith(("_fact","_cf"))}))
T=pd.DataFrame(rows)
os.makedirs("model_outputs/" + SPEC,exist_ok=True)
T.to_csv("model_outputs/" + SPEC + "/forecast_exposure_" + INIT + ".csv",index=False)
pd.set_option("display.width",250)
print(T.round(1).to_string(index=False))

f=lambda v:"--" if pd.isna(v) else "$<$1" if 0<v<0.5 else format(v,".0f")
lab=lambda g:("Global" if g=="Global" else rlab.get(g,g.replace("_"," "))).replace("&","\\&")
body=[]
for prod,title in [("k","Tuned forecast rule (fraction of realisations $\\geq$ k, frequency bias 1)"),
		("p50","Conservative rule ($\\geq$ 50\\% of realisations)")]:
	body.append("\\multicolumn{9}{l}{\\textit{" + title + "}} \\\\")
	X=T[T["product"].isin([prod,prod + "_all"])]
	for _,t in X.iterrows():
		if t.region=="Global":
			for r,why in NOT_FORECAST:
				body.append(lab(r) + " (" + format(int((LR.region==r).sum()),",") + ") & \\multicolumn{8}{c}{\\textit{not forecast: " + why + "}} \\\\")
			body.append("\\hline")
		cells=[lab(t.region) + " (" + format(t.n,",") + ")"]+[f(t[k + "_" + s]) for k,_ in METRICS for s in ["fact","cf"]]
		body.append(" & ".join(cells) + " \\\\")
	body.append("\\hline")
caption=("Forecast and counterfactual exposure of coral reef locations to heat stress and heat-driven bleaching, " + window.replace("-","--") +
	" (forecast initialised " + pd.Period(INIT,"M").strftime("%B %Y") + "): percentage of the coral reef area (Allen Coral Atlas Coral/Algae habitat) of the forecast locations (number of locations in brackets) where the "
	"threshold is reached at any time in this period, in the forecast (F) and in the counterfactual forecast without current "
	"warming (CF). Bleaching is the modelled heat-driven bleaching (zero-DHW baseline) of the coral reef province's impact model; "
	"severe bleaching ($\\geq$ 30\\%) is not evaluated in the NW Pacific (--), whose impact model levels off below this level; its reef area counts as not severely bleached in the global values. Exposure: the fraction of the 1000 realisations (forecast "
	"member $\\times$ warming-slope sample $\\times$ impact-parameter draw; for DHW the forecast members) reaching the threshold "
	"is at least k, tuned per threshold, coral reef province and lead month to an unbiased frequency over the hindcasts (upper block), or at least 50\\% (lower block). "
	"Global: percentage of the reef area of all five forecast coral reef provinces, for every threshold; All reef locations: the same exposed area as a percentage of the reef area of all " + format(NALL,",") + " reef "
	"locations, counting the provinces without a forecast and the locations with gaps in the observed CoralTemp record as not exposed.")
tex=(r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\usepackage{array}
\newcolumntype{R}{>{\raggedright\arraybackslash}p{0.95cm}}
\newcolumntype{N}{>{\raggedleft\arraybackslash}p{0.75cm}}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{17.5cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{lNNNNNNNN}
\hline
 & \multicolumn{2}{c}{""" + METRICS[0][1] + r"""} & \multicolumn{2}{c}{""" + METRICS[1][1] + r"""} & \multicolumn{2}{c}{""" + METRICS[2][1] + r"""} & \multicolumn{2}{c}{""" + METRICS[3][1] + r"""} \\
Coral reef province (locations) & F & CF & F & CF & F & CF & F & CF \\
\hline
""" + "\n".join(body) + r"""
\end{tabular}
\end{minipage}
\end{document}
""")
os.makedirs("tables",exist_ok=True)
name="tables/forecast_exposure_" + INIT + "_" + SPEC
open(name + ".tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
for ext in ["aux","log"]:
	os.remove(name + "." + ext)
print("Saved " + name + ".{tex,pdf,jpg}")
