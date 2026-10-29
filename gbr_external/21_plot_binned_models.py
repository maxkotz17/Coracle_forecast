import os
import sys
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

#Plan Stage 2b outputs from 20 (data/model_outputs/binned_models.csv, binned_linear.csv):
# figs/binned_models.png: binned FE coefficients (relative to the lowest bin, at the bin's mean DHW, 95% CI; horizontal
#   bar = bin extent) and the linear DHW-only fit on the same surveys (dashed: slope x (DHW - mean DHW of the reference
#   bin)), per sample: global and GBR for Coracle (grey), GBR in-water (Coracle + transects + RHIS; orange) and the new
#   baseline (colour); other regions new baseline only (= Coracle up to 16 Coral Sea transect surveys)
# tables/table_binned_models.{tex,pdf,jpg}
#Run from inside gbr_external/ after 20.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()
B=pd.read_csv("data/model_outputs/binned_models.csv")
B=B[~B.lat_int]
L=pd.read_csv("data/model_outputs/binned_linear.csv")
order=["Global","Caribbean","Coral_Triangle","East_Africa","GBR","SW_Pacific","Red_Sea","Other"]
labels={"Global":"Global","Caribbean":"Caribbean","Coral_Triangle":"Coral Triangle","East_Africa":"East Africa","GBR":"Great Barrier Reef",
	"SW_Pacific":"SW Pacific","Red_Sea":"Red Sea","Other":"Other reefs"}
colors={"Global":"k","Caribbean":"#2a78d6","Coral_Triangle":"#eb6834","East_Africa":"#1baf7a","GBR":"#e87ba4","SW_Pacific":"#6250d6",
	"Red_Sea":"#c0392b","Other":"0.45"}
scol={"Coracle":"0.6","In-water":"#eda100"}
off={"Coracle":-0.25,"In-water":0.0,"New baseline":0.25}
x=np.linspace(0,12,50)

fig,axs=plt.subplots(2,4,figsize=(WIDTH,4.4),sharex=True)
for ax,reg in zip(axs.ravel(),order):
	for s in ["Coracle","In-water","New baseline"]:
		d=B[(B.region==reg)&(B["sample"]==s)]
		if not len(d):
			continue
		c=colors[reg] if s=="New baseline" else scol[s]
		l=L[(L.region==reg)&(L["sample"]==s)].iloc[0]
		ax.plot(x,l.slope*(x-l.ref_dhw),color=c,lw=0.9,ls="--")
		xm=d.dhw_mean.values+off[s]*(len(B[B.region==reg]["sample"].unique())>1)
		ax.errorbar(xm,d.estimate,yerr=1.96*d.se,fmt="o",color=c,ms=3,lw=0.9,capsize=1.5,mfc=c if s=="New baseline" else "white",zorder=3)
		ax.hlines(d.estimate,d.lo,np.minimum(d.hi,12),color=c,lw=0.5,alpha=0.5)
	ax.axhline(0,color="0.6",lw=0.5)
	ax.set_xlim(0,12)
	ax.set_ylim(-15,75)
	ax.text(0.03,0.95,labels[reg],transform=ax.transAxes,fontsize=7,va="top",color=colors[reg])
	ax.spines[["top","right"]].set_visible(False)
for ax in axs[1]:
	ax.set_xlabel("Degree heating weeks (°C-weeks)")
for ax in axs[:,0]:
	ax.set_ylabel("Coral bleaching (%)")
for i,ax in enumerate(axs.ravel()):
	ax.text(-0.02,1.03,"abcdefgh"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h=[Line2D([],[],ls="",marker="o",mfc="white",mec="0.6",ms=4),Line2D([],[],ls="",marker="o",mfc="white",mec="#eda100",ms=4),
	Line2D([],[],ls="",marker="o",mfc="k",mec="k",ms=4),Line2D([],[],color="k",ls="--",lw=0.9)]
fig.legend(h,["Coracle","GBR in-water (Coracle + transects + RHIS)","New baseline (+ aerial)","Linear model"],loc="upper center",ncol=4,frameon=False)
fig.tight_layout(rect=(0,0,1,0.95))
os.makedirs("figs",exist_ok=True)
fig.savefig("figs/binned_models.png",dpi=300)
print("Saved figs/binned_models.png")

#Table
os.makedirs("tables",exist_ok=True)
f=lambda v,d=1:format(v,"." + str(d) + "f").replace("-","$-$")
body=[]
for reg in order:
	for s in ["Coracle","In-water","New baseline"]:
		d=B[(B.region==reg)&(B["sample"]==s)]
		if not len(d):
			continue
		l=L[(L.region==reg)&(L["sample"]==s)].iloc[0]
		binlab=lambda r:(f(r.lo,0) + "--" + f(r.hi,0) if np.isfinite(r.hi) else "$\\geq$ " + f(r.lo,0))
		bins="; ".join(binlab(r) + ": " + f(r.estimate) + " (" + f(r.se) + ")" for r in d.iloc[1:].itertuples())
		body.append(" & ".join([labels[reg],s,format(int(l.n_used),","),binlab(d.iloc[0]),bins,f(l.slope,2) + " (" + f(l.se,2) + ")"]) + " \\\\")
caption=("Binned fixed-effects bleaching models (Coracle 08 specification without latitude interaction): DHW bin dummies "
	"$|$ site + year + ecoregion $\\times$ month fixed effects, per region (the Great Barrier Reef per data step: Coracle; "
	"in-water = Coracle + transects + RHIS; new baseline = + aerial surveys). Bins 0--1, 1--2, 2--4, 4--6, 6--8, $\\geq$ 8 "
	"DHW; a bin with fewer than 30 surveys is merged into the bin below. Bin coefficients: \\% bleached relative to the "
	"reference bin, standard errors in brackets (Conley 200 km; Great Barrier Reef clustered by survey year). Linear: DHW "
	"slope of the linear model on the same surveys. Eastern Indo-Pacific: no estimable bins.")
header="Region & Sample & Obs. & Ref. bin & Bin coefficients (DHW bin: estimate (SE)) & Linear \\\\"
tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{22cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{llrlp{11.5cm}r}
\hline
""" + header + r"""
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
open("tables/table_binned_models.tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/table_binned_models.tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/table_binned_models.pdf","tables/table_binned_models"],check=True)
for ext in ["aux","log"]:
	os.remove("tables/table_binned_models." + ext)
print("Saved tables/table_binned_models.{tex,pdf,jpg}")
