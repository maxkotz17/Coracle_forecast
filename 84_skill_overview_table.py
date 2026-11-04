import os
import sys
import subprocess
import numpy as np
import pandas as pd

#Tables of the globally pooled numbers of Figure 1 (60, incl. the anomaly-correlation column of the `four` variant; user
#2026-11-04), one for DHW >= 4 and one for bleaching >= 10%: score by lead month, the climatology's score (where the figure
#shows it) and significance (* = above the one-sided 95th percentile of the figure's test: paired year-swap vs the flat
#leave-one-year-out climatology for aggregate and spatial SEDI, vs zero for the within-cell / within-site SEDI and the
#anomaly correlations). Inputs as 60: data/skill/{dhw_vs_clim,dhw_within_site_sedi,skill_regional_pct,
#anomcorr_shuffle_significance}.csv (59, 76) and model_outputs/<spec>/{skill_vs_clim,within_site_sedi,within_season_roc,
#timing_anomcorr}.csv (75). Output: tables/skill_overview_{dhw,bleaching}_<spec>.{tex,pdf,jpg}
#Usage: python 84_skill_overview_table.py [spec, default v2_mixed]

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
OUT="model_outputs/" + SPEC + "/"
D="data/skill/"

def series(T,lead_col,leads,val="value",sig="significant",clim=None):
	T=T.set_index(lead_col).reindex(leads)
	return dict(v=T[val].values,s=T[sig].fillna(False).astype(bool).values if sig else np.zeros(len(leads),bool),
		c=(T[clim].iloc[0] if clim else np.nan))

#### DHW >= 4 ####
LD=list(range(1,8))
DS=pd.read_csv(D + "dhw_vs_clim.csv")
DT=pd.read_csv(D + "dhw_within_site_sedi.csv")
A=pd.read_csv(D + "skill_regional_pct.csv")
A=A[(A.threshold==4)&(A.stratum=="all")&(A.region=="Global")]
AS=pd.read_csv(D + "anomcorr_shuffle_significance.csv")
AS=AS[(AS.stratum=="all")&(AS.region=="Global")]
A=A.merge(AS[["lead_month","significant"]],on="lead_month",how="left")
ds=lambda m,s:DS[(DS.metric==m)&(DS.stratum==s)]
dhw=[("Regional (anomaly correlation of \\% cells)",None),
	("\\quad Global",series(A,"lead_month",LD,val="anom_corr")),
	("Aggregate (SEDI, tuned k)",None),
	("\\quad All months",series(ds("sedi_k","All"),"lead",LD,clim="clim")),
	("\\quad El Ni\\~no",series(ds("sedi_k","El Nino"),"lead",LD,clim="clim")),
	("\\quad Non-El Ni\\~no",series(ds("sedi_k","non-El Nino"),"lead",LD,clim="clim")),
	("Temporal (SEDI within cell-months)",None),
	("\\quad All cells",series(DT[DT.region=="All"],"lead",LD)),
	("Spatial (SEDI)",None),
	("\\quad Within months",series(ds("sedi_within_month","All"),"lead",LD,clim="clim")),
	("\\quad Within province-months",series(ds("sedi_within","All"),"lead",LD,clim="clim"))]

#### Bleaching >= 10% ####
LB=list(range(0,8))
BB=pd.read_csv(OUT + "skill_vs_clim.csv")
BT=pd.read_csv(OUT + "within_site_sedi.csv")
WW=pd.read_csv(OUT + "within_season_roc.csv")
TT=pd.read_csv(OUT + "timing_anomcorr.csv")
bb=lambda s:BB[(BB.metric=="sedi_P2")&(BB.stratum==s)]
ww=lambda m:WW[(WW.metric==m)&(WW.stratum=="All")]
bl=[("Regional (anomaly correlation of \\% bleached)",None),
	("\\quad All provinces",series(TT[TT.region=="All"],"lead",LB)),
	("Aggregate (SEDI, tuned k)",None),
	("\\quad All surveys",series(bb("All"),"lead",LB,clim="clim")),
	("\\quad El Ni\\~no",series(bb("El Nino"),"lead",LB,clim="clim")),
	("\\quad Non-El Ni\\~no",series(bb("non-El Nino"),"lead",LB,clim="clim")),
	("Temporal (SEDI within sites)",None),
	("\\quad All sites",series(BT[BT.region=="All"],"lead",LB,clim="clim")),
	("Spatial (SEDI)",None),
	("\\quad Within seasons",series(ww("sedi_within_season_global"),"lead",LB,clim="clim")),
	("\\quad Within province-seasons",series(ww("sedi_within_season"),"lead",LB,clim="clim"))]

def fmt(v,s):
	if not np.isfinite(v):
		return ""
	t=format(v,".2f").replace("-","$-$")
	return t + ("$^{*}$" if s else "\\phantom{$^{*}$}")
def table(rows,leads,name,caption,obs):
	hdr=" & ".join(["Score"]+[("Obs." if (obs and l==0) else str(l)) for l in leads]+["Clim."]) + " \\\\"
	body=[]
	for lab,s in rows:
		if s is None:
			body.append("\\multicolumn{" + str(len(leads)+2) + "}{l}{\\textit{" + lab + "}} \\\\")
			continue
		body.append(" & ".join([lab]+[fmt(v,g) for v,g in zip(s["v"],s["s"])]+[fmt(s["c"],False) if np.isfinite(s["c"]) else "--"]) + " \\\\")
	tex=(r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{17cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{l""" + "r"*(len(leads)+1) + r"""}
\hline
 & \multicolumn{""" + str(len(leads)) + r"""}{c}{Forecast lead month} & \\
""" + hdr + r"""
\hline
""" + "\n".join(body) + r"""
\\[-6pt]\hline
\end{tabular}
\end{minipage}
\end{document}
""")
	os.makedirs("tables",exist_ok=True)
	fn="tables/" + name + "_" + SPEC
	open(fn + ".tex","w").write(tex)
	subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",fn + ".tex"],check=True,stdout=subprocess.DEVNULL)
	subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",fn + ".pdf",fn],check=True)
	for ext in ["aux","log"]:
		os.remove(fn + "." + ext)
	print("Saved " + fn + ".{tex,pdf,jpg}")

SIG=("$^{*}$ significant at the one-sided 5\\% level: aggregate and spatial SEDI against the flat leave-one-year-out "
	"climatology (paired year-swap permutation; its score in the last column), temporal SEDI and anomaly correlations "
	"against zero (years / seasons permuted within coral reef provinces). ")
table(dhw,LD,"skill_overview_dhw",
	"Hindcast skill of the forecast heat stress (DHW $\\geq$ 4), pooled over all forecast coral reef provinces (numbers of "
	"Figure 1). Regional: anomaly correlation of the percentage of reef cells with DHW $\\geq$ 4 (ensemble median), observed vs "
	"forecast, across initialisations. Aggregate: SEDI of the cell-level yes/no forecast (fraction of members $\\geq$ k, k tuned "
	"per province and lead month to frequency bias 1, leave-one-year-out). Temporal: SEDI within cell $\\times$ calendar month "
	"over years (the observed number of event years called yes from the top of the forecast). Spatial: SEDI within target months "
	"over all provinces, or within province-months (the observed number of cells called yes). " + SIG,obs=False)
table(bl,LB,"skill_overview_bleaching",
	"Hindcast skill of the forecast heat-driven bleaching ($\\geq$ 10\\%) at the validation surveys, pooled over all forecast "
	"coral reef provinces (numbers of Figure 1); observations = observed heat-driven bleaching (observed minus the zero-DHW "
	"baseline of the province model); lead Obs. = impact model with observed DHW. Regional: anomaly correlation of province-season "
	"mean heat-driven \\% bleached (within-site anomalies), observed vs forecast mean. Aggregate: SEDI of the yes/no forecast "
	"(fraction of the 1000 realisations $\\geq$ k, k tuned per province and lead month, leave-one-year-out). Temporal: SEDI within "
	"sites over seasons (climatology: all-years climatology, which ranks a site's seasons only by survey month; not tested "
	"against it). Spatial: SEDI within seasons over all provinces, or within province-seasons. " + SIG,obs=True)
