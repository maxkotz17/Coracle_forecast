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
#   bin)), per sample: global and GBR for Coracle (grey) and the new baseline (colour); other regions new baseline only (= Coracle up to 16 Coral Sea transect surveys). Below each panel:
#   sigmoid fits of 25 for global and GBR (solid, 95% band; same reference alignment). Below each panel:
#   histogram of the DHW of the surveys used (0.5-DHW steps, log scale; filled = new baseline, line = Coracle), dotted = bin edges
# tables/table_binned_models.{tex,pdf,jpg}
#Usage: python 21_plot_binned_models.py [fine] (bins of 20 fine; outputs with suffix _fine). Run from inside bleaching_additions/exploratory/gbr/ after 20.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"../../..")
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()
SUF="_fine" if "fine" in sys.argv[1:] else ""
B=pd.read_csv("data/model_outputs/binned_models" + SUF + ".csv")
B=B[~B.lat_int]
L=pd.read_csv("data/model_outputs/binned_linear" + SUF + ".csv")
order=["Global","Caribbean","Coral_Triangle","East_Africa","GBR","SW_Pacific","Red_Sea","Other"]
labels={"Global":"Global","Caribbean":"Caribbean","Coral_Triangle":"Coral Triangle","East_Africa":"East Africa","GBR":"Great Barrier Reef",
	"SW_Pacific":"SW Pacific","Red_Sea":"Red Sea","Other":"Other reefs"}
colors={"Global":"k","Caribbean":"#2a78d6","Coral_Triangle":"#eb6834","East_Africa":"#1baf7a","GBR":"#e87ba4","SW_Pacific":"#6250d6",
	"Red_Sea":"#c0392b","Other":"0.45"}
scol={"Coracle":"0.6","In-water":"#eda100"}
off={"Coracle":-0.2,"New baseline":0.2}
x=np.linspace(0,12,50)

H=pd.read_csv("data/model_outputs/binned_dhw" + SUF + ".csv")
#Sigmoid fits of 25 (global and GBR, new baseline): f(DHW) - f(mean DHW of the reference bin), 95% band from 2000
#parameter draws
SIG=pd.read_csv("data/model_outputs/sigmoid_fits.csv").set_index("sample") if os.path.exists("data/model_outputs/sigmoid_fits.csv") else None
def sigmoid_curve(reg,xref):
	r=SIG.loc[reg]
	V=pd.read_csv("data/model_outputs/sigmoid_vcov_" + reg + ".csv",index_col=0).loc[["A","x0","s"],["A","x0","s"]].values
	P=np.random.default_rng(0).multivariate_normal([r.A,r.x0,r.s],V,2000)
	P[:,2]=np.maximum(P[:,2],0.1)
	f=lambda A,x0,s,X:A/(1+np.exp(-(X-x0)/s))
	cur=f(P[:,[0]],P[:,[1]],P[:,[2]],x[None,:])-f(P[:,[0]],P[:,[1]],P[:,[2]],xref)
	return f(r.A,r.x0,r.s,x)-f(r.A,r.x0,r.s,xref),np.percentile(cur,[2.5,97.5],axis=0)
slab={"Coracle":"Coracle","New baseline":"New baseline"}
fig=plt.figure(figsize=(WIDTH,5.4))
gs=fig.add_gridspec(5,4,height_ratios=[3,1,0.55,3,1],hspace=0.12,wspace=0.3)
hb=np.arange(0,12.5,0.5)
axs=[]
for k,reg in enumerate(order):
	row=0 if k<4 else 3
	ax=fig.add_subplot(gs[row,k%4])
	hx=fig.add_subplot(gs[row+1,k%4],sharex=ax)
	axs.append(ax)
	samples=[s_ for s_ in ["Coracle","New baseline"] if len(B[(B.region==reg)&(B["sample"]==s_)])]
	for s_ in samples:
		d=B[(B.region==reg)&(B["sample"]==s_)]
		c=colors[reg] if s_=="New baseline" else scol[s_]
		l=L[(L.region==reg)&(L["sample"]==s_)].iloc[0]
		ax.plot(x,l.slope*(x-l.ref_dhw),color=c,lw=0.9,ls="--")
		if SIG is not None and s_=="New baseline" and reg in SIG.index:
			y,band=sigmoid_curve(reg,l.ref_dhw)
			ax.fill_between(x,band[0],band[1],color=c,alpha=0.12,lw=0)
			ax.plot(x,y,color=c,lw=1.2)
		xm=d.dhw_mean.values+off[s_]*(len(samples)>1)
		ax.errorbar(xm,d.estimate,yerr=1.96*d.se,fmt="o",color=c,ms=3,lw=0.9,capsize=1.5,mfc=c if s_=="New baseline" else "white",
			zorder=3,label=slab[s_] if len(samples)>1 else None)
		ax.hlines(d.estimate,d.lo,np.minimum(d.hi,12),color=c,lw=0.5,alpha=0.5)
		v=H[(H.region==reg)&(H["sample"]==s_)].DHW.clip(upper=12-1e-6)
		if s_=="New baseline":
			hx.hist(v,bins=hb,color=c,alpha=0.6,lw=0)
		else:
			hx.hist(v,bins=hb,histtype="step",color=c,lw=0.8)
	for e in B[(B.region==reg)&(B["sample"]==samples[-1])].hi.values[:-1]:
		hx.axvline(e,color="k",lw=0.5,ls=":")
		ax.axvline(e,color="0.85",lw=0.4,ls=":",zorder=0)
	hx.set_yscale("log")
	hx.set_ylim(0.8,2e4)
	hx.set_yticks([1,100,10000])
	hx.set_yticklabels(["1","10²","10⁴"],fontsize=5.5)
	hx.spines[["top","right"]].set_visible(False)
	ax.axhline(0,color="0.6",lw=0.5)
	ax.set_xlim(0,12)
	ax.set_ylim(-15,92)
	ax.tick_params(labelbottom=False)
	ax.text(0.03,0.95,labels[reg],transform=ax.transAxes,fontsize=7,va="top",color=colors[reg])
	ax.spines[["top","right"]].set_visible(False)
	if len(samples)>1:
		ax.legend(loc="upper left",bbox_to_anchor=(0.0,0.9),frameon=False,fontsize=5.5,handletextpad=0.2,borderaxespad=0.2)
	if k%4==0:
		ax.set_ylabel("Coral bleaching (%)")
		hx.set_ylabel("Surveys",fontsize=6)
	if k>=4:
		hx.set_xlabel("DHW (°C-weeks)")
for i,ax in enumerate(axs):
	ax.text(-0.02,1.03,"abcdefgh"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h=[Line2D([],[],ls="",marker="o",mfc="0.3",mec="0.3",ms=4),Line2D([],[],color="0.3",ls="--",lw=0.9),Line2D([],[],color="0.3",lw=1.2)]
fig.legend(h,["Binned model (95% CI; bar = bin extent)","Linear model","Sigmoid model (95% CI)"],loc="upper center",ncol=3,frameon=False)
fig.subplots_adjust(left=0.07,right=0.99,top=0.93,bottom=0.08)
os.makedirs("figs",exist_ok=True)
fig.savefig("figs/binned_models" + SUF + ".png",dpi=300)
print("Saved figs/binned_models" + SUF + ".png")

#Table
os.makedirs("tables",exist_ok=True)
f=lambda v,d=1:format(v,"." + str(d) + "f").replace("-","$-$")
body=[]
for reg in order:
	for s in ["Coracle","New baseline"]:
		d=B[(B.region==reg)&(B["sample"]==s)]
		if not len(d):
			continue
		l=L[(L.region==reg)&(L["sample"]==s)].iloc[0]
		binlab=lambda r:(f(r.lo,0) + "--" + f(r.hi,0) if np.isfinite(r.hi) else "$\\geq$ " + f(r.lo,0))
		bins="; ".join(binlab(r) + ": " + f(r.estimate) + " (" + f(r.se) + ")" for r in d.iloc[1:].itertuples())
		body.append(" & ".join([labels[reg],s,format(int(l.n_used),","),binlab(d.iloc[0]),bins,f(l.slope,2) + " (" + f(l.se,2) + ")"]) + " \\\\")
caption=("Binned fixed-effects bleaching models (Coracle 08 specification without latitude interaction): DHW bin dummies "
	"$|$ site + year + ecoregion $\\times$ month fixed effects, per region (global and Great Barrier Reef: Coracle and "
	"the new baseline = Coracle + GBR transects, RHIS and aerial surveys). Bins " + ("1 DHW wide to 8, then 8--10, 10--12, $\\geq$ 12" if SUF else "1 DHW wide to 8, then 8--10, 10--12, $\\geq$ 12 (global, Great Barrier Reef) and 0--1, 1--2, 2--4, 4--6, 6--8, $\\geq$ 8 (other regions)") + " "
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
open("tables/table_binned_models" + SUF + ".tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/table_binned_models" + SUF + ".tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/table_binned_models" + SUF + ".pdf","tables/table_binned_models" + SUF + ""],check=True)
for ext in ["aux","log"]:
	os.remove("tables/table_binned_models" + SUF + "." + ext)
print("Saved tables/table_binned_models" + SUF + ".{tex,pdf,jpg}")
