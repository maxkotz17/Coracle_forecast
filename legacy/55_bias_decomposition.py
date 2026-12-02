import subprocess
import numpy as np
from coracle_utils import FORECAST_PROVINCES
import pandas as pd
from impact import Impact,drop_excluded

#Why the v2 products no longer under-call bleaching: frequency bias (predicted / observed surveys with >= 10% bleaching)
#of the deterministic rule "heat-driven bleaching >= 10%" with observed DHW (lead 0) and leave-one-year-out central
#parameters, for coracle_v1 / v2_linear / v2_mixed, on the v2 validation sample (26 v2), split by survey source (Coracle
#vs new GBR surveys) and, for Coracle surveys, by region; plus the DHW at which each model predicts 10%.
#Output: tables/bias_decomposition.{tex,pdf,jpg}. Run locally after 53.

D="data/bleach_validation/"
S=pd.read_csv(D + "surveys_v2.csv",low_memory=False).dropna(subset=["obs_cell"])
S=drop_excluded(S)  #targeted exclusions of 65
S["region"]=S.coord_id.map(pd.read_csv("data/location_regions.csv").set_index("coord_id").region)
S["src"]=np.where(S.survey>=1000000,"New GBR surveys","Coracle surveys")
S["y"]=S.Percent_Bleached>=10
specs=["coracle_v1","v2_linear","v2_mixed"]
for spec in specs:
	I=Impact(spec)
	S["p_" + spec]=I.bleach(S.obs_cell.values,I.model_of(S.coord_id.values),S.Latitude_Degrees.abs().values,years=S.Date_Year.values)>=10
rlab={"Caribbean":"Tropical Atlantic","Western_Indian_Ocean":"Western Indian Ocean","NW_Pacific":"NW Pacific","Tropical_Eastern_Pacific":"Tropical E. Pacific","Coral_Triangle":"Coral Triangle","Central_Pacific":"Central Pacific","East_Africa":"East Africa",
	"Eastern_Indo_Pacific":"E. Indo-Pacific","GBR":"Great Barrier Reef","Other":"Other reefs","Red_Sea":"Red Sea","SW_Pacific":"SW Pacific"}
groups=[("All surveys",S),("\\quad Coracle surveys",S[S.src=="Coracle surveys"]),("\\quad New GBR surveys",S[S.src=="New GBR surveys"])]
groups+=[("\\qquad " + rlab[k],g) for k,g in S[S.src=="Coracle surveys"].groupby("region")]
body=[]
for lab,g in groups:
	cells=[lab,format(len(g),","),format(int(g.y.sum()),",")]
	cells+=[format(g["p_" + s].sum()/max(g.y.sum(),1),".2f") for s in specs]
	body.append(" & ".join(cells) + " \\\\")
print("\n".join(body))
#DHW at which the v2_mixed model of each forecast coral reef province reaches 10% heat-driven bleaching (full fit)
_I=Impact("v2_mixed");_g=np.arange(0,30.01,0.01)
_d10=lambda m:_g[np.argmax(_I.bleach(_g,np.full(len(_g),m))>=10)] if (_I.bleach(_g,np.full(len(_g),m))>=10).any() else None
dhw10="; ".join(rlab[m] + " " + format(_d10(m),".1f") for m in sorted(FORECAST_PROVINCES) if _d10(m) is not None)
caption=("Frequency bias (surveys predicted / observed with $\\geq$ 10\\% bleaching) of the rule heat-driven bleaching "
	"$\\geq$ 10\\% with observed DHW and leave-one-year-out parameters, on the validation surveys of the new baseline, by "
	"impact-model specification: Coracle v1 (global, DHW $\\times$ $|$latitude$|$), all-linear coral reef province models, mixed "
	"(v2\\_mixed: sigmoid or linear per coral reef province). Coracle surveys are split by coral reef province. DHW at which the "
	"mixed model predicts 10\\% heat-driven bleaching: " + dhw10 + ".")
tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{16cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{lrrrrr}
\hline
Surveys & n & Observed $\geq$ 10\% & Coracle v1 & Linear & Mixed \\
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
open("tables/bias_decomposition.tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/bias_decomposition.tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/bias_decomposition.pdf","tables/bias_decomposition"],check=True)
for ext in ["aux","log"]:
	subprocess.run(["rm","-f","tables/bias_decomposition." + ext])
print("Saved tables/bias_decomposition.{tex,pdf,jpg}")
