import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"../../..")
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()

#Diagnostics of the HCBC additions (04) and their effect on the impact models (05):
# a: % bleached vs DHW of the kept site-months (main specification), 2015 (% of colonies) and 2019 (% of coral cover);
#    crosses = post-peak repeat rounds excluded (ASU December 2019)
# b: sites surveyed in both 2015 and 2019: change in % bleached vs change in DHW (2019 minus 2015)
# c: linear DHW slope (95% CI) per group and variant of 05
#Output: figs/hawaii_diagnostics.png, tables/compare_models.{tex,pdf,jpg}. Run locally after 05.

A=pd.read_csv("../../data/hawaii/hawaii_additions_surveys.csv")
C=pd.read_csv("data/compare_models.csv")
os.makedirs("figs",exist_ok=True)
fig,axs=plt.subplots(1,3,figsize=(WIDTH,2.6),layout="constrained")
ycol={2014:"0.5",2015:"#d9822b",2016:"#7b3294",2017:"#1b9e77",2019:"#2a6fb0"}
ax=axs[0]
for y,g in A[A.keep].groupby("Date_Year"):
	ax.scatter(g.DHW,g.Percent_Bleached,s=10,color=ycol.get(y,"0.2"),edgecolor="white",lw=0.3,label=str(y) + " (n=" + str(len(g)) + ")")
p=A[A.post_peak]
ax.scatter(p.DHW,p.Percent_Bleached,s=14,marker="x",color="k",lw=0.7,label="Post-peak (excluded)")
ax.set_xlabel("DHW (°C-weeks)")
ax.set_ylabel("Coral bleaching (%)")
ax.legend(frameon=False,loc="upper left",fontsize=6)
ax=axs[1]
k=A[A.keep].groupby(["Site_ID","Date_Year"])[["DHW","Percent_Bleached"]].mean().unstack()
k=k.loc[:,k.columns.get_level_values(1).isin([2015,2019])].dropna()     #sites surveyed in both events (2016/2017 GCBE3 rows since 2026-10-30)
if 2015 in k.DHW and 2019 in k.DHW:
	dx=k.DHW[2019]-k.DHW[2015]
	dy=k.Percent_Bleached[2019]-k.Percent_Bleached[2015]
	ax.scatter(dx,dy,s=12,color="0.3",edgecolor="white",lw=0.3)
	b=np.polyfit(dx,dy,1)
	xx=np.array([dx.min(),dx.max()])
	ax.plot(xx,np.polyval(b,xx),color="k",lw=1)
	ax.text(0.03,0.97,"n = " + str(len(dx)) + " sites, slope " + format(b[0],".1f"),transform=ax.transAxes,va="top",fontsize=6)
ax.axhline(0,color="0.7",lw=0.5)
ax.axvline(0,color="0.7",lw=0.5)
ax.set_xlabel("ΔDHW, 2019 − 2015")
ax.set_ylabel("Δ bleaching (%-points)")
ax=axs[2]
groups=["SW_Pacific_EIP","EIP_realm","Hawaii","Global"]
glab={"SW_Pacific_EIP":"Central\nPacific","EIP_realm":"E Indo-Pac.\nrealm","Hawaii":"Hawaii","Global":"Global"}
vcol={"none":"0.6","main":"k","peak_bleach":"#d9822b","gcbd_link":"#2a6fb0"}
vlab={"none":"Without Hawaii","main":"With Hawaii","peak_bleach":"Peak-bleaching selection","gcbd_link":"Linked to GCBD sites"}
for j,(v,c) in enumerate(vcol.items()):
	d=C[C.variant==v].set_index("group").reindex(groups)
	x=np.arange(len(groups))+(j-1.5)*0.18
	ok=d.se>1e-6
	ax.errorbar(x[ok],d.slope[ok],yerr=1.96*d.se[ok],fmt="o",color=c,ms=3,lw=0.8,capsize=1.5,label=vlab[v])
ax.axhline(0,color="0.7",lw=0.5)
ax.set_xticks(range(len(groups)))
ax.set_xticklabels([glab[g] for g in groups],fontsize=6)
ax.set_ylabel("DHW slope (%/DHW)")
ax.set_ylim(-3,7)
ax.legend(frameon=False,fontsize=5.5,loc="upper left")
for a,l in zip(axs,"abc"):
	a.spines[["top","right"]].set_visible(False)
	a.text(-0.02,1.03,l,transform=a.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.savefig("figs/hawaii_diagnostics.png",dpi=300)
print("Saved figs/hawaii_diagnostics.png")

#Table of 05
import subprocess
os.makedirs("tables",exist_ok=True)
fm=lambda v:format(v,".2f").replace("-","$-$")
body=[]
for g in groups:
	for v in vcol:
		r=C[(C.group==g)&(C.variant==v)]
		if not len(r):
			continue
		r=r.iloc[0]
		body.append(" & ".join([glab[g].replace("\n"," ").replace("&","\\&"),vlab[v],format(int(r.n),","),str(int(r.hawaii_added)),
			str(int(r.n_dhw4)),str(int(r.years_dhw4)),fm(r.slope) + " (" + (fm(r.se) if r.se>1e-6 else "--") + ")"]) + " \\\\")
tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{18.5cm}
\captionof{table}{Effect of the Hawaii Coral Bleaching Collaborative surveys (2014, 2015, 2019) on the linear DHW slope
(\%/DHW; fixed effects site + year + ecoregion $\times$ month; SE Conley 200 km). With Hawaii: site-months at sites with
$\geq$ 2 site-months, post-peak repeat rounds excluded. Peak-bleaching selection: one site-month per site and event,
the highest \% bleached (outcome-based, for comparison). Linked to GCBD sites: HCBC sites within 0.25 km of a Coracle GCBD
Hawaii site share its site. -- = not identified.}
\centering
\footnotesize
\begin{tabular}{llrrrrr}
\hline
Group & Variant & Obs. & Hawaii added & DHW $\geq$ 4 & Years DHW $\geq$ 4 & Slope (SE) \\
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
