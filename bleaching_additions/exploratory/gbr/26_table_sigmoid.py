import os
import subprocess
import pandas as pd

#LaTeX/JPG table of the sigmoid fits of 25 (data/model_outputs/sigmoid_fits.csv) -> tables/table_sigmoid.{tex,pdf,jpg}.
#Run from inside bleaching_additions/exploratory/gbr/ after 25.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.makedirs("tables",exist_ok=True)
R=pd.read_csv("data/model_outputs/sigmoid_fits.csv")
f=lambda v,d=2:format(v,"." + str(d) + "f").replace("-","$-$")
lab={"Global":"Global","GBR":"Great Barrier Reef"}
body=[" & ".join([lab[r["sample"]],format(int(r.n_used),","),f(r.A,1) + " (" + f(r.se_A,1) + ")",f(r.x0) + " (" + f(r.se_x0) + ")",
	f(r.s) + " (" + f(r.se_s) + ")",f(r.max_heat_driven,1),f(r.slope_at_x0),f(r.linear_slope),f(r.dBIC,1)]) + " \\\\" for _,r in R.iterrows()]
caption=("Sigmoid bleaching response. Percent bleached = $A / (1 + \\exp(-(\\mathrm{DHW} - x_0)/s))$ + site + year + "
	"ecoregion $\\times$ month fixed effects (fixest feNmlm, gaussian), new baseline (Coracle + Great Barrier Reef "
	"transects, RHIS and aerial surveys), global and Great Barrier Reef samples. $A$: upper level of the response "
	"(\\%); $x_0$: DHW at half of $A$ ($^\\circ$C-weeks); $s$: width ($^\\circ$C-weeks); maximum heat-driven bleaching = "
	"$A - f(0)$; slope at $x_0$ = $A/(4s)$ (\\% per $^\\circ$C-week), vs the slope of the linear DHW model on the same "
	"surveys. $\\Delta$BIC: sigmoid minus linear (same fixed effects; negative favours the sigmoid). Standard errors in "
	"brackets: Conley 200 km (global), clustered by survey year (Great Barrier Reef).")
header="Sample & Obs. & $A$ & $x_0$ & $s$ & Max. heat-driven & Slope at $x_0$ & Linear slope & $\\Delta$BIC \\\\"
tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{18cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{lrrrrrrrr}
\hline
""" + header + r"""
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
open("tables/table_sigmoid.tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/table_sigmoid.tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/table_sigmoid.pdf","tables/table_sigmoid"],check=True)
for ext in ["aux","log"]:
	os.remove("tables/table_sigmoid." + ext)
print("Saved tables/table_sigmoid.{tex,pdf,jpg}")
