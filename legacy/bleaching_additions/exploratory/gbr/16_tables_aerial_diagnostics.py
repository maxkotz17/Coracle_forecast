import os
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

#Plan Stage 1 diagnostic tables (LaTeX -> PDF/JPG, as 12):
# table_aerial_footprint: aerial reef size (13) and DHW heterogeneity within reefs (14), by reef maximum dimension
# table_aerial_vs_inwater: in-water % bleached by aerial category for aerial scores with in-water surveys on the same
#   reef / within 5 km (15), vs the Eakin et al. 2026 mid-points
#Outputs: tables/table_aerial_footprint.{tex,pdf,jpg}, tables/table_aerial_vs_inwater.{tex,pdf,jpg}.
#Run from inside bleaching_additions/exploratory/gbr/ after 13, 14 (HPC output copied back) and 15.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.makedirs("tables",exist_ok=True)

def render(name,caption,colspec,header,body,width="18cm"):
	tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{""" + width + r"""}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{""" + colspec + r"""}
\hline
""" + header + r"""
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
	open("tables/" + name + ".tex","w").write(tex)
	subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/" + name + ".tex"],check=True,stdout=subprocess.DEVNULL)
	subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/" + name + ".pdf","tables/" + name],check=True)
	for ext in ["aux","log"]:
		os.remove("tables/" + name + "." + ext)
	print("Saved tables/" + name + ".{tex,pdf,jpg}")

#Footprint
R=pd.read_csv("data/aerial_footprint.csv")
D=pd.read_csv("data/aerial_dhw_spread.csv").merge(R[["Site_ID","max_dim_km"]],on="Site_ID")
D["ad"]=(D.dhw_used-D.dhw_wmean).abs()
bins=[(0,5,"$\\leq$ 5"),(5,10,"5--10"),(10,20,"10--20"),(20,np.inf,"$>$ 20")]
f=lambda v,d=1:format(v,"." + str(d) + "f")
def frow(lab,r,d,bold=False):
	cells=[lab,format(len(r),","),format(len(d),","),f(r.area_km2.median()),f(r.max_dim_km.median()),
		str(int(r.n_cells.median())) + " (" + str(int(r.n_cells.min())) + "--" + str(int(r.n_cells.max())) + ")",
		f(d.dhw_range.median(),2) + " (" + f(d.dhw_range.quantile(0.9),2) + ")",f(100*(d.dhw_range<=1).mean(),0),
		f(d.ad.median(),2) + " (" + f(d.ad.quantile(0.95),2) + ")"]
	if bold:
		cells=["\\textbf{" + c + "}" for c in cells]
	return " & ".join(cells) + " \\\\"
body=[frow(lab,R[(R.max_dim_km>lo)&(R.max_dim_km<=hi)],D[(D.max_dim_km>lo)&(D.max_dim_km<=hi)]) for lo,hi,lab in bins]
r=R[R.max_dim_km.notna()]
body.append(frow("All",r,D[D.Site_ID.isin(r.Site_ID)],True))
d=D.dropna(subset=["dhw_wmean"])
caption=("Spatial footprint of the Great Barrier Reef aerial bleaching observations, by reef size. Reefs: aerial survey "
	"units (reef ID) matched to the GBRMPA / Torres Strait reef outlines (" + format(len(r),",") + " of " + format(len(R),",") +
	" reefs); maximum dimension = longest side of the minimum rotated rectangle around the outline. CoralTemp cells: 0.05$^\\circ$ "
	"cells the outline intersects, median (range). Within-reef DHW range: maximum minus minimum observed CoralTemp DHW "
	"across these cells in the survey month, median (90th percentile), and the share of observations with a range "
	"$\\leq$ 1 $^\\circ$C-week. $|$DHW used $-$ reef mean$|$: difference between the DHW assigned to the observation "
	"(nearest forecast location) and the outline-area-weighted mean over the reef's cells, median (95th percentile); "
	"correlation between the two over all observations r = " + f(np.corrcoef(d.dhw_used,d.dhw_wmean)[0,1],3) + ".")
header=("Max. dimension & Reefs & Obs. & Area & Max. dim. & CoralTemp & Within-reef & Range & $|$DHW used $-$ \\\\\n"
	"(km) & & & (km$^2$) & (km) & cells & DHW range & $\\leq$ 1 (\\%) & reef mean$|$ \\\\")
render("table_aerial_footprint",caption,"lrrrrrrrr",header,body)

#Aerial vs in-water
MID={0:0.0,1:5.5,2:20.5,3:45.5,4:80.5}
RANGE={0:(0,1),1:(1,10),2:(10,30),3:(30,60),4:(60,100)}
CAT={0:"$<$ 1",1:"1--10",2:"10--30",3:"30--60",4:"$>$ 60"}
MA=pd.read_csv("data/aerial_inwater_pairs.csv")
M=MA[MA.depth=="all"]
def mrow(c,m,bold=False):
	cells=[CAT[c] if c is not None else "All",f(MID[c]) if c is not None else ""]
	for how in ["same reef","within 5 km"]:
		v=m[m.match==how].inwater
		c_=m[m.match==how]["cat"]
		inr=(v>=c_.map(lambda k:RANGE[k][0]))&(v<=c_.map(lambda k:RANGE[k][1]))
		cells+= [str(len(v)),f(v.median(),0) + " (" + f(v.quantile(0.25),0) + "--" + f(v.quantile(0.75),0) + ")" if len(v) else "",
			f((m[m.match==how].pct-v).mean()).replace("-","$-$"),f(100*inr.mean(),0) if len(v) else ""]
	if bold:
		cells=["\\textbf{" + x + "}" if x else x for x in cells]
	return " & ".join(cells) + " \\\\"
body=[mrow(c,M[M["cat"]==c]) for c in range(5)]+[mrow(None,M,True)]
rho={how:spearmanr(m.pct,m.inwater).statistic for how,m in M.groupby("match")}
caption=("Aerial bleaching categories vs in-water surveys on the Great Barrier Reef. Aerial reef scores (categories "
	"converted to \\% with the range mid-points of Eakin et al. 2026) paired with in-water surveys of the same year and "
	"month $\\pm$ 1: Coracle Population-level surveys (GCBD) and the new transect and RHIS site-months (\\% of live coral "
	"bleached). Same reef: in-water position inside the reef outline buffered by 1 km; within 5 km: of the aerial reef "
	"position. Coracle records identical to the aerial value were dropped (same record). Each aerial score is compared with "
	"the mean of its in-water partners. n: aerial scores with partners; in-water \\%: median (IQR); difference: mean of "
	"aerial mid-point minus in-water \\%; in range: share of in-water values within the aerial category range. All pairs are from 2016 and 2017. Spearman correlation: same reef " + f(rho["same reef"],2) +
	", within 5 km " + f(rho["within 5 km"],2) + ".")
header=("Aerial & Mid-point & \\multicolumn{4}{c}{Same reef} & \\multicolumn{4}{c}{Within 5 km} \\\\\n"
	"category (\\%) & (\\%) & n & In-water \\% & Difference & In range (\\%) & n & In-water \\% & Difference & In range (\\%) \\\\")
render("table_aerial_vs_inwater",caption,"lrrrrrrrrr",header,body,width="18cm")

#Aerial vs in-water by in-water depth
def drow(dep,bold=False):
	cells=[{"all":"All","<= 6 m":"$\\leq$ 6 m","> 6 m":"$>$ 6 m"}[dep]]
	for how in ["same reef","within 5 km"]:
		m=MA[(MA.depth==dep)&(MA.match==how)]
		inr=(m.inwater>=m["cat"].map(lambda k:RANGE[k][0]))&(m.inwater<=m["cat"].map(lambda k:RANGE[k][1]))
		top=m[m["cat"]==4].inwater
		cells+=[str(len(m)),f((m.pct-m.inwater).mean()).replace("-","$-$"),f(100*inr.mean(),0),f(spearmanr(m.pct,m.inwater).statistic,2),
			f(top.median(),0) + " (" + str(len(top)) + ")"]
	if bold:
		cells=["\\textbf{" + x + "}" for x in cells]
	return " & ".join(cells) + " \\\\"
body=[drow("all",True),drow("<= 6 m"),drow("> 6 m")]
caption=("Aerial bleaching scores vs in-water surveys on the Great Barrier Reef by depth of the in-water surveys (pairs as in "
	"the previous table; aerial observers score the shallow reef flat and crest). n: aerial scores with in-water partners at "
	"that depth; difference: mean of aerial mid-point minus in-water \\%; in range: share of in-water values within the "
	"aerial category range; $\\rho$: Spearman correlation; $>$ 60\\% class: median in-water \\% (n) for reefs scored "
	"$>$ 60\\% from the air (mid-point 80.5\\%). Depth: Coracle Depth\\_m, transect / RHIS site depth.")
header=("In-water & \\multicolumn{5}{c}{Same reef} & \\multicolumn{5}{c}{Within 5 km} \\\\\n"
	"depth & n & Difference & In range (\\%) & $\\rho$ & $>$ 60\\% class & n & Difference & In range (\\%) & $\\rho$ & $>$ 60\\% class \\\\")
render("table_aerial_vs_inwater_depth",caption,"lrrrrrrrrrr",header,body,width="19cm")
