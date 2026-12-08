import os
import sys
import subprocess
import numpy as np
import pandas as pd
from coracle_utils import FORECAST_PROVINCES,LATEST_INIT,reef_weights,provinces_for
from skillplots import rlab

#Forecast risk table (user 2026-12-08), one table without caption for DHW >= 4, heat-driven bleaching >= 10% and >= 30%, cells "forecast (counterfactual)": % of the coral reef area of
#each province at > 50% chance (csv also > 33% and > 30%) and above the tuned k, in the forecast and in the counterfactual without current warming. Chance = fraction of members (DHW forecast) / of the 1000 realisations
#reaching the threshold at any time in lead months 2-7 (19's P_*); tuned k = the fraction in any single lead month reaches k(province, lead) (19's exposed_*, as table 83).
#Rows: the four provinces chosen by the user (TABLE_PROVINCES) and their combined reef area (user 2026-12-08); the csv also holds the Tropical Atlantic and Global (all five forecast provinces).
#Second version _noNWP (user 2026-12-08): without the NW Pacific in any row or denominator (total = Three_provinces).
#Input: 19's data/pixel_metrics_<tag>_<spec>.csv, k of 79 / 41. Output: tables/forecast_risk_<init>_<spec>[_noNWP].{tex,pdf,jpg},
#model_outputs/<spec>/forecast_risk_<init>.csv
#Usage: python 110_risk_level_table.py [init, default coracle_utils.LATEST_INIT] [spec, default v2_mixed]

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
SPEC=sys.argv[2] if len(sys.argv)>2 else "v2_mixed"
TABLE_PROVINCES=["GBR","Coral_Triangle","Western_Indian_Ocean","NW_Pacific"]
VERSIONS={"Four_provinces":(TABLE_PROVINCES,""),"Three_provinces":([r for r in TABLE_PROVINCES if r!="NW_Pacific"],"_noNWP")}          #total row: (provinces, file suffix)
tag=INIT + "_dGMT2025_coraltemp"
M=pd.read_csv("data/pixel_metrics_" + tag + "_" + SPEC + ".csv")
W=reef_weights(M.coord_id.values)
KB="model_outputs/" + SPEC + "/"
kd=pd.read_csv("model_outputs/dhw_k_regional_allyears.csv")
METRICS=[("DHW4","DHW",4,"DHW $\\geq$ 4",kd[kd.threshold==4]),
	("Bleaching10","Bleaching",10,"Bleaching $\\geq$ 10\\%",pd.read_csv(KB + "bleaching_agreement_k_regional_allyears.csv")),
	("Bleaching30","Bleaching",30,"Bleaching $\\geq$ 30\\%",pd.read_csv(KB + "t30/bleaching_agreement_k_regional_allyears.csv"))]
LEVELS=["p50","p33","p30","k"]          #csv
SHOWN={"p50":"$>$50\\%","k":"tuned-k\\%"}          #table columns (33% dropped 2026-12-08, user; still in the csv)
lab=lambda g:"All " + g.split("_")[0].lower() + " provinces" if g in VERSIONS else rlab[g].replace("&","\\&")
f=lambda v:"--" if pd.isna(v) else "$<$1" if 0<v<0.5 else "$>$99" if 99.5<=v<100-1e-6 else format(v,".0f")
rows=[]
for key,var,thr,_,K in METRICS:
	for g in FORECAST_PROVINCES+["Four_provinces","Three_provinces","Global"]:
		m=np.ones(len(M),bool) if g=="Global" else M.region.isin(VERSIONS[g][0]).values if g in VERSIONS else (M.region==g).values
		k=K[(K.group==g)&K.lead.between(2,7)].k
		d=dict(metric=key,region=g,n=int(m.sum()),area_km2=W[m].sum(),k_min=k.min(),k_max=k.max())
		ok=g=="Global" or g in VERSIONS or g in provinces_for(var,thr)
		for s in ["fact","cf"]:
			p=M["P_" + key + "_" + s].fillna(0).values[m]       #no severe bleaching forecast in the NW Pacific: not exposed in the totals
			for l,e in zip(LEVELS,[p>0.5,p>0.33,p>0.3,M["exposed_" + key + "_" + s].values[m].astype(bool)]):
				d[s + "_" + l]=100*(W[m]@e)/W[m].sum() if ok else np.nan
		rows.append(d)
T=pd.DataFrame(rows)
T.to_csv(KB + "forecast_risk_" + INIT + ".csv",index=False)
pd.set_option("display.width",250)
print(T.round(2).to_string(index=False))

cell=lambda t,l:"--" if pd.isna(t["fact_" + l]) else f(t["fact_" + l]) + " (" + f(t["cf_" + l]) + ")"
X=T.set_index(["region","metric"])
heads=" & ".join("\\multicolumn{2}{c}{\\textbf{" + m[3] + "}}" for m in METRICS)
sub=" & ".join("\\shortstack{" + SHOWN[l] + "\\\\chance}" for m in METRICS for l in SHOWN)
for total,(provs,suffix) in VERSIONS.items():
	body=[("\\hline\n" if r==total else "") + " & ".join([lab(r)]+[cell(X.loc[(r,m[0])],l) for m in METRICS for l in SHOWN]) + " \\\\" for r in provs+[total]]
	tex=(r"""\documentclass[border=6pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{booktabs}
\begin{document}
\footnotesize
\setlength{\tabcolsep}{4pt}
\begin{tabular}{l@{\hspace{10pt}}cc@{\hspace{16pt}}cc@{\hspace{16pt}}cc}
\toprule
 & """ + heads + r""" \\
\cmidrule(r{12pt}){2-3}\cmidrule(r{12pt}){4-5}\cmidrule{6-7}
\shortstack[l]{\% of reef area: forecast\\(without current warming)} & """ + sub + r""" \\
\midrule
""" + "\n".join(body).replace("\\hline","\\midrule") + r"""
\bottomrule
\end{tabular}
\end{document}
""")
	name="tables/forecast_risk_" + INIT + "_" + SPEC + suffix
	open(name + ".tex","w").write(tex)
	subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
	subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
	for ext in ["aux","log"]:
		os.remove(name + "." + ext)
	print("Saved " + name + ".{tex,pdf,jpg}")
