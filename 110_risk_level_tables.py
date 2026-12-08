import os
import sys
import subprocess
import numpy as np
import pandas as pd
from coracle_utils import FORECAST_PROVINCES,LATEST_INIT,reef_weights,provinces_for
from skillplots import rlab

#Forecast risk tables (user 2026-12-08), one per threshold (DHW >= 4, heat-driven bleaching >= 10%, >= 30%): % of the coral reef area of each province at >= 50% chance,
#>= 33% chance and above the tuned k, in the forecast and in the counterfactual without current warming. Chance = fraction of members (DHW forecast) / of the 1000 realisations
#reaching the threshold at any time in lead months 2-7 (19's P_*); tuned k = the fraction in any single lead month reaches k(province, lead) (19's exposed_*, as table 83).
#Rows: the four provinces chosen by the user (TABLE_PROVINCES); and their combined reef area (user 2026-12-08); the csv also holds the Tropical Atlantic and Global (all five forecast provinces).
#Input: 19's data/pixel_metrics_<tag>_<spec>.csv, k of 79 / 41. Output: tables/forecast_risk_<dhw4|bleaching10|bleaching30>_<init>_<spec>.{tex,pdf,jpg},
#model_outputs/<spec>/forecast_risk_<init>.csv
#Usage: python 110_risk_level_tables.py [init, default coracle_utils.LATEST_INIT] [spec, default v2_mixed]

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
SPEC=sys.argv[2] if len(sys.argv)>2 else "v2_mixed"
TABLE_PROVINCES=["GBR","Coral_Triangle","Western_Indian_Ocean","NW_Pacific"]
tag=INIT + "_dGMT2025_coraltemp"
M=pd.read_csv("data/pixel_metrics_" + tag + "_" + SPEC + ".csv")
window=pd.read_csv("data/forecast_stats_pixels_" + tag + "_leads2-7_" + SPEC + ".csv").window.iloc[0]
W=reef_weights(M.coord_id.values)
KB="model_outputs/" + SPEC + "/"
kd=pd.read_csv("model_outputs/dhw_k_regional_allyears.csv")
METRICS=[("DHW4","DHW",4,"heat stress of at least 4 $^{\\circ}$C-weeks (DHW $\\geq$ 4)",kd[kd.threshold==4]),
	("Bleaching10","Bleaching",10,"heat-driven bleaching of at least 10\\% of coral colonies",pd.read_csv(KB + "bleaching_agreement_k_regional_allyears.csv")),
	("Bleaching30","Bleaching",30,"severe heat-driven bleaching (at least 30\\% of coral colonies)",pd.read_csv(KB + "t30/bleaching_agreement_k_regional_allyears.csv"))]
LEVELS=["p50","p33","k"]
lab=lambda g:"All four provinces" if g=="Four_provinces" else rlab[g].replace("&","\\&")
f=lambda v:"--" if pd.isna(v) else "$<$1" if 0<v<0.5 else "$>$99" if 99.5<=v<100-1e-6 else format(v,".0f")
rows=[]
for key,var,thr,_,K in METRICS:
	for g in FORECAST_PROVINCES+["Four_provinces","Global"]:
		m=np.ones(len(M),bool) if g=="Global" else M.region.isin(TABLE_PROVINCES).values if g=="Four_provinces" else (M.region==g).values
		k=K[(K.group==g)&K.lead.between(2,7)].k
		d=dict(metric=key,region=g,n=int(m.sum()),area_km2=W[m].sum(),k_min=k.min(),k_max=k.max())
		ok=g in ("Global","Four_provinces") or g in provinces_for(var,thr)
		for s in ["fact","cf"]:
			p=M["P_" + key + "_" + s].fillna(0).values[m]       #no severe bleaching forecast in the NW Pacific: not exposed in the totals
			for l,e in zip(LEVELS,[p>=0.5,p>=0.33,M["exposed_" + key + "_" + s].values[m].astype(bool)]):
				d[s + "_" + l]=100*(W[m]@e)/W[m].sum() if ok else np.nan
		rows.append(d)
T=pd.DataFrame(rows)
T.to_csv(KB + "forecast_risk_" + INIT + ".csv",index=False)
pd.set_option("display.width",250)
print(T.round(2).to_string(index=False))

for key,var,thr,text,_ in METRICS:
	X=T[T.metric==key].set_index("region").loc[TABLE_PROVINCES+["Four_provinces"]]
	body=[("\\hline\n" if r=="Four_provinces" else "") + " & ".join([lab(r) + " (" + format(t.n,",") + ")"]+[f(t[s + "_" + l]) for s in ["fact","cf"] for l in LEVELS]) + " \\\\" for r,t in X.iterrows()]
	ktxt=", ".join(lab(r) + " " + format(t.k_min,".2f") + "--" + format(t.k_max,".2f") for r,t in X.iterrows() if not pd.isna(t.k_min) and not pd.isna(t.fact_k))
	caption=("Coral reef area at risk of " + text + ", " + window.replace("-","--") + " (forecast initialised " + pd.Period(INIT,"M").strftime("%B %Y") + "): percentage of the coral reef area "
		"(Allen Coral Atlas Coral/Algae habitat) of each coral reef province (number of reef locations in brackets), in the forecast and in the counterfactual forecast without current warming. "
		"$\\geq$ 50\\% and $\\geq$ 33\\% chance: at least this fraction of the " + ("forecast members (counterfactual: 1000 realisations, forecast member $\\times$ warming-slope sample)" if var=="DHW" else
		"1000 realisations (forecast member $\\times$ impact-parameter draw; counterfactual also $\\times$ warming-slope sample)") + " reaches the threshold at any time in this period. "
		"Tuned k: in at least one month, the fraction reaching the threshold in that month is at least k, tuned per province and lead month so that the threshold is predicted as often as it was observed in the hindcasts "
		"(k over these lead months: " + ktxt + "). " +
		("Severe bleaching is not forecast in the NW Pacific (--), whose impact model levels off below 30\\%; its reef area counts as not severely bleached in the total. " if thr==30 else "") +
		"All four provinces: percentage of their combined reef area. $>$99: at least 99.5\\% but not all of the reef area; $<$1: above zero but below 0.5\\%. Chances are forecast probabilities and are not recalibrated.")
	tex=(r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\usepackage{array}
\newcolumntype{N}{>{\raggedleft\arraybackslash}p{1.45cm}}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{17.5cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{lNNN@{\hspace{0.8cm}}NNN}
\hline
 & \multicolumn{3}{c}{Forecast} & \multicolumn{3}{c}{Without current warming} \\
Coral reef province (locations) & $\geq$ 50\% & $\geq$ 33\% & Tuned k & $\geq$ 50\% & $\geq$ 33\% & Tuned k \\
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
""")
	name="tables/forecast_risk_" + key.lower() + "_" + INIT + "_" + SPEC
	open(name + ".tex","w").write(tex)
	subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
	subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
	for ext in ["aux","log"]:
		os.remove(name + "." + ext)
	print("Saved " + name + ".{tex,pdf,jpg}")
