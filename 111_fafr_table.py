import os
import sys
import subprocess
import numpy as np
import pandas as pd
from coracle_utils import LATEST_INIT,reef_weights
from skillplots import rlab

#FAFR table (user 2026-12-08; no caption, the user writes it): Great Barrier Reef, Coral Triangle, Western Indian Ocean and the three together, heat-driven bleaching >= 10% and >= 30%.
#Reef area at risk = % of the province's reef area with P_f >= 0.1 (19's P_*_fact over the 1000 realisations, lead months 2-7; FAFR = 1 - P_cf / P_f is defined only there);
#FAFR > 0.5 / > 0.8 = % of that area at risk, as Figure 4 (93, curves over the locations at risk). The csv also holds the shares of ALL reef area (*_all) and Global (five provinces, Figure 4).
#Input: 19's data/pixel_metrics_<tag>_<spec>.csv. Output: tables/forecast_fafr_<init>_<spec>.{tex,pdf,jpg}, model_outputs/<spec>/forecast_fafr_<init>.csv
#Usage: python 111_fafr_table.py [init, default coracle_utils.LATEST_INIT] [spec, default v2_mixed]

INIT=sys.argv[1] if len(sys.argv)>1 else LATEST_INIT
SPEC=sys.argv[2] if len(sys.argv)>2 else "v2_mixed"
PROVINCES=["GBR","Coral_Triangle","Western_Indian_Ocean"]
TOTAL="Three_provinces"
M=pd.read_csv("data/pixel_metrics_" + INIT + "_dGMT2025_coraltemp_" + SPEC + ".csv")
W=reef_weights(M.coord_id.values)
rows=[]
for t in [10,30]:
	F=M["FAFR_Bleaching" + str(t)].values
	risk=M["P_Bleaching" + str(t) + "_fact"].values>=0.1
	assert (np.isfinite(F)==risk).all()
	for g in PROVINCES+[TOTAL,"Global"]:
		m=np.ones(len(M),bool) if g=="Global" else M.region.isin(PROVINCES if g==TOTAL else [g]).values
		d=dict(threshold=t,region=g,n=int(m.sum()),n_risk=int((m&risk).sum()),area_km2=W[m].sum(),risk=100*W[m&risk].sum()/W[m].sum())
		for c in [0.5,0.8]:
			a=W[m&(F>c)].sum()
			d["fafr" + str(c)]=100*a/W[m&risk].sum()
			d["fafr" + str(c) + "_all"]=100*a/W[m].sum()
		rows.append(d)
T=pd.DataFrame(rows)
T.to_csv("model_outputs/" + SPEC + "/forecast_fafr_" + INIT + ".csv",index=False)
pd.set_option("display.width",250)
print(T.round(1).to_string(index=False))

f=lambda v:"$<$1" if 0<v<0.5 else "$>$99" if 99.5<=v<100-1e-6 else format(v,".0f")
X=T.set_index(["region","threshold"])
body="\n".join(("\\midrule\n" if g==TOTAL else "") + " & ".join(["All three provinces" if g==TOTAL else rlab[g]]+[f(X.loc[(g,t),c]) for t in [10,30] for c in ["risk","fafr0.5","fafr0.8"]]) + " \\\\"
	for g in PROVINCES+[TOTAL])
tex=r"""\documentclass[border=6pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{booktabs}
\begin{document}
\footnotesize
\setlength{\tabcolsep}{6pt}
\begin{tabular}{l@{\hspace{14pt}}ccc@{\hspace{20pt}}ccc}
\toprule
 & \multicolumn{3}{c}{\textbf{Bleaching $\geq$ 10\%}} & \multicolumn{3}{c}{\textbf{Bleaching $\geq$ 30\%}} \\
\cmidrule(r{14pt}){2-4}\cmidrule{5-7}
 & Reef area & \multicolumn{2}{c@{\hspace{20pt}}}{\% of area at risk with} & Reef area & \multicolumn{2}{c}{\% of area at risk with} \\
 & at risk (\%) & FAFR $>$ 0.5 & FAFR $>$ 0.8 & at risk (\%) & FAFR $>$ 0.5 & FAFR $>$ 0.8 \\
\midrule
""" + body + r"""
\bottomrule
\end{tabular}
\end{document}
"""
name="tables/forecast_fafr_" + INIT + "_" + SPEC
open(name + ".tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
for ext in ["aux","log"]:
	os.remove(name + "." + ext)
print("Saved " + name + ".{tex,pdf,jpg}")
