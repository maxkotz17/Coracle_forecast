import os
import sys
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from skillplots import rlab

#SI diagnostic table (user 2026-11-03): why the climatology does well at WHICH reefs bleach within a coral reef province.
#Within each province x survey month (year-month) with >= 8 distinct reef cells surveyed, the Spearman correlation across
#cells between the climatology (75: observed DHW of the other years 1986-2025 at the cell and calendar month through the
#impact model; leave-one-year-out) and the DHW observed in that month. DHW is relative to a fixed maximum monthly mean
#(CRW, 1985-2012 recentred to ~1988), so sites that have warmed more since then, or are more variable, exceed it more
#often; this recurring spatial pattern is shared by the climatology and by each year's heat stress.
#Columns: number of province-months, median and interquartile range of the correlation, and the median in province-months
#with >= 20% heat-driven bleaching events. Output: tables/climatology_dhw_correlation_<spec>.{tex,pdf,jpg}, model_outputs/<spec>/
#climatology_dhw_correlation.csv. Usage: python 81_climatology_dhw_correlation.py [spec, default v2_mixed] (after 47, 75)

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
OUT="model_outputs/" + SPEC + "/"
P=pd.read_parquet(OUT + "survey_prob.parquet")
C=pd.read_parquet(OUT + "clim_loyo_survey.parquet").set_index("survey").loc[P.survey]
S=pd.read_csv("data/bleach_validation/surveys_v2.csv",low_memory=False).set_index("survey").loc[P.survey]
P["clim"]=C.s_clim.values
P["coord"]=S.coord_id.values
P["obsdhw"]=S.obs_cell.values
rows=[]
for (r,yy,mm),g in P.groupby(["region","Date_Year","Date_Month"]):
	ev=g.y.mean()
	g=g.drop_duplicates("coord")
	if len(g)<8 or g.obsdhw.std()==0 or g.clim.std()==0:
		continue
	rows.append(dict(region=r,year=yy,month=mm,n_cells=len(g),rho=spearmanr(g.clim,g.obsdhw).statistic,event_rate=ev))
R=pd.DataFrame(rows)
R.to_csv(OUT + "climatology_dhw_correlation.csv",index=False)
def summ(d):
	e=d[d.event_rate>=0.2]
	return pd.Series(dict(n=len(d),median=d.rho.median(),q25=d.rho.quantile(0.25),q75=d.rho.quantile(0.75),
		n_event=len(e),median_event=e.rho.median() if len(e) else np.nan))
T=pd.concat([R.groupby("region").apply(summ,include_groups=False),summ(R).to_frame("All").T])
print(T.round(2).to_string())
f=lambda v:"" if pd.isna(v) else format(v,".2f").replace("-","$-$")
body=[" & ".join([("All provinces" if r=="All" else rlab.get(r,r)).replace("&","\\&"),str(int(t.n)),f(t["median"]),f(t.q25) + " to " + f(t.q75),
	str(int(t.n_event)),f(t.median_event)]) + " \\\\" for r,t in T.iterrows()]
body.insert(len(body)-1,"\\hline")
caption=("Spatial correspondence between the climatology and each month's heat stress within coral reef provinces: Spearman "
	"correlation across surveyed reef cells (province-months with $\\geq$ 8 cells) between the leave-one-year-out climatology "
	"(observed DHW of the other years 1986--2025 at the cell and calendar month, through the impact model) and the DHW observed "
	"in that month. Event months: $\\geq$ 20\\% of surveys with heat-driven bleaching $\\geq$ 10\\%. DHW is relative to a "
	"fixed maximum monthly mean (about 1988), so cells that have warmed more since then, or are more variable, exceed it more often.")
tex=(r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{17cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{llllll}
\hline
Province & Province-months & Median & Interquartile range & Event months & Median (event months) \\
\hline
""" + "\n".join(body) + r"""
\\[-6pt]\hline
\end{tabular}
\end{minipage}
\end{document}
""")
os.makedirs("tables",exist_ok=True)
name="tables/climatology_dhw_correlation_" + SPEC
open(name + ".tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
for ext in ["aux","log"]:
	os.remove(name + "." + ext)
print("Saved " + name + ".{tex,pdf,jpg}")
