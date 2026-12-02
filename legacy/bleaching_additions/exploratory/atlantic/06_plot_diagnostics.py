import os
import sys
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"../../..")
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()

#Diagnostics of the NOAA CRW Atlantic additions (04, 05) for the Caribbean (Tropical Atlantic) impact model:
# a: binned fixed-effects coefficients of the NW Pacific model without (Coracle only) and with the additions, linear
#    fits (relative to the lowest bin's mean DHW)
# b: linear DHW slope (95% CI) per variant of 05
#Outputs: figs/atl_diagnostics.png, tables/compare_models.{tex,pdf,jpg}. Run locally after 05.

C=pd.read_csv("data/compare_models.csv").set_index("variant")
B=pd.read_csv("data/binned.csv")
vlab={"none":"Coracle only","main":"With additions","frrp":"+ Florida Reef Resilience Program only","other_programmes":"+ other programmes only",
	"peak_bleach":"Peak-bleaching selection","additions_only":"Additions only"}
vcol={"none":"0.6","main":"k","frrp":"#2a6fb0","other_programmes":"#d9822b","peak_bleach":"#7b3294","additions_only":"#1baf7a"}
os.makedirs("figs",exist_ok=True)
fig,axs=plt.subplots(1,2,figsize=(WIDTH,2.6),layout="constrained",width_ratios=[1.2,1])
ax=axs[0]
x=np.linspace(0,12,50)
for j,v in enumerate(["none","main"]):
	d=B[B.variant==v]
	off=(j-0.5)*0.25
	ax.errorbar(d.dhw_mean+off,d.estimate,yerr=1.96*d.se,fmt="o",color=vcol[v],ms=3,lw=0.9,capsize=1.5,label=vlab[v] + " (n=" + format(int(C.n[v]),",") + ")")
	ax.plot(x,C.slope[v]*(x-d.dhw_mean.iloc[0]),color=vcol[v],lw=0.9,ls="--")
ax.axhline(0,color="0.7",lw=0.5)
ax.set_xlim(0,12)
ax.set_xlabel("DHW (°C-weeks)")
ax.set_ylabel("Coral bleaching (%)")
ax.legend(frameon=False,loc="upper left",fontsize=6)
ax=axs[1]
for k,v in enumerate(vlab):
	ax.errorbar(k,C.slope[v],yerr=1.96*C.se[v],fmt="o",color=vcol[v],ms=3.5,lw=0.9,capsize=1.5)
ax.axhline(0,color="0.7",lw=0.5)
ax.set_xticks(range(len(vlab)))
tick={"none":"Coracle\nonly","main":"With\nadditions","frrp":"+ FRRP\nonly","other_programmes":"+ other\nprogrammes","peak_bleach":"Peak-\nbleaching\nselection","additions_only":"Additions\nonly"}
ax.set_xticklabels([tick[v] for v in vlab],fontsize=5.5)
ax.set_ylabel("Caribbean DHW slope (%/DHW)")
for a,l in zip(axs,"ab"):
	a.spines[["top","right"]].set_visible(False)
	a.text(-0.02,1.03,l,transform=a.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.savefig("figs/atl_diagnostics.png",dpi=300)
print("Saved figs/atl_diagnostics.png")

os.makedirs("tables",exist_ok=True)
fm=lambda v:format(v,".2f").replace("-","$-$")
body=[" & ".join([vlab[v],format(int(r.n),","),str(int(r.n_dhw4)),str(int(r.years_dhw4)),fm(r.slope) + " (" + fm(r.se) + ")"]) + " \\\\" for v,r in C.iterrows()]
tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{15cm}
\captionof{table}{Caribbean (Tropical Atlantic) impact model (linear DHW slope, \%/DHW; fixed effects site + year +
ecoregion $\times$ month; SE Conley 200 km) without and with additional surveys from the NOAA Coral Reef Watch Global Coral
Bleaching Database (numeric \% bleached, Reef Check and literal copies of Coracle surveys removed; sites with $\geq$ 2
site-months, post-peak repeat rounds excluded, observations within 10 km of a forecast location). FRRP: Florida Reef
Resilience Program. Peak-bleaching selection: outcome-based, for comparison only.}
\centering
\footnotesize
\begin{tabular}{lrrrr}
\hline
Variant & Obs. & DHW $\geq$ 4 & Years DHW $\geq$ 4 & Slope (SE) \\
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
open("tables/compare_models.tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/compare_models.tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/compare_models.pdf","tables/compare_models"],check=True)
for ext in ["aux","log"]:
	os.remove("tables/compare_models." + ext)
print("Saved tables/compare_models.{tex,pdf,jpg}")
