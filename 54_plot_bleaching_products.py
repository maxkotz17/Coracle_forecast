import os
import sys
import subprocess
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
apply_figstyle()

#Plan Stage 3: hindcast skill of the three bleaching forecast products (bleaching >= 10%), leave-one-year-out impact
#models of specification <spec> (53; v2_mixed main, v2_linear sensitivity), 1000 realisations (hindcast member x
#parameter draw), year-resampled 95% intervals:
# P1 "50% agreement": >= 50% of realisations predict >= 10% heat-driven bleaching (zero-DHW baseline)    (47, Zero)
# P2 "tuned k": >= k of realisations, k tuned per lead by LOYO to frequency bias 1                       (41)
#(P3 "50% + fixed effects" (44, 47 Ecoregion) is no longer shown: user decision 2026-10-29)
#Argument "regions": rows = all surveys, El Nino, non-El Nino, GBR, Caribbean, Coral Triangle (S + NE), other regions;
#row labels give the number of surveys (and with >= 10% bleaching)
#ROC area and Brier skill score (vs the LOYO base rate) are those of the realisation fraction p, so P1 and P2 share them.
#Grey dotted: P1 of coracle_v1 (global model with latitude interaction, Coracle surveys only; 47 without spec).
#Products shown (user decision 2026-10-29): 50% agreement and k tuned per region (41: GBR, Caribbean, Coral Triangle,
#other regions pooled). Filled markers = significant against random (year-shuffled) forecasts (56; Jacox et al.
#2022); BSS and SEDI also > 0. Argument "ci": shade year-resampled 95% intervals (SI version, suffix _ci).
#Columns ROC | BSS | SEDI | H | F | FAR | bias (as 40/47); rows all / El Nino / non-El Nino surveys; lead 0 = observed
#DHW; ROC: dashed = climatological reference (lead -1).
#Outputs: figs/hindcast_validation/<spec>/bleaching_products.png, tables/bleaching_products_<spec>.{tex,pdf,jpg}
#Usage: python 54_plot_bleaching_products.py <spec> [regions] [ci] [t20] (t20: bleaching >= 20%, from 41/47/56 <spec> t20). Run locally after 41, 44 and 47 <spec>.

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
REG="regions" in sys.argv[2:]
CI="ci" in sys.argv[2:]
#"elnino" (with regions): regional rows within El Nino windows (user 2026-10-30) -> *_regions_elnino*
EN="elnino" in sys.argv[2:]
#Bleaching significance (filled markers): "sig=obs" random-year exposure (72 staged, random_year_obs_significance.csv),
#"sig=full" random exposure + random regional impact model (survey-weighted draws, random_year_full_significance.csv), "sig=full_uniform"
#the same with uniform draws of the regional model (user 2026-10-30: main), default: year shuffle (56)
SIGNAME=next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("sig=")),None)
SIGFILE={"obs":"random_year_obs_significance.csv","full":"random_year_full_significance.csv",
	"full_uniform":"random_year_full_uniform_significance.csv",None:"shuffle_significance.csv"}[SIGNAME]
SIGSUF="" if SIGNAME is None else "_sig-" + SIGNAME

SUF=("_regions" if REG else "") + ("_elnino" if EN else "") + ("_ci" if CI else "")
from impact import threshold_arg
THR,TSUB=threshold_arg(sys.argv[2:])
T20=THR!=10
OUT="model_outputs/" + SPEC + "/" + TSUB
FIG="figs/hindcast_validation/" + SPEC + "/" + TSUB
Q=pd.read_csv(OUT + "probabilistic_bleaching.csv")
A=pd.read_csv(OUT + "bleaching_agreement_scores.csv")
AR=pd.read_csv(OUT + "bleaching_agreement_scores_by_region.csv").rename(columns={"group":"stratum"})
A=pd.concat([A,AR[AR.stratum!="All"]],ignore_index=True)
V1=pd.read_csv("model_outputs/probabilistic_bleaching.csv")
SH=pd.read_csv(OUT + SIGFILE).set_index(["stratum","lead","metric"])
#Sample sizes per row (surveys, surveys with >= 10% bleaching)
PS=pd.read_parquet(OUT + "survey_prob.parquet")
_reg=PS.region.fillna("Other")
from skillplots import bleach_regions,rlab
_m={"All":np.ones(len(PS),bool),"El Nino":PS.elnino.values,"non-El Nino":~PS.elnino.values}
_m.update({r:(_reg==r).values for r in bleach_regions})
_m.update({r + "|El Nino":(_reg==r).values&PS.elnino.values for r in bleach_regions})
NOBS={k:(int(m.sum()),int(PS.y.values[m].sum())) for k,m in _m.items()}
yn={"sedi":"SEDI","hit_rate":"Hit rate H","false_alarm_rate":"False alarm rate F","false_alarm_ratio":"False alarm ratio",
	"freq_bias":"Frequency bias"}
cols=[("roc","ROC area"),("bss","Brier skill score")]+list(yn.items())
prods={"P1":"50% agreement","P2":"Tuned k (regional)"}
pcol={"P1":"#2a78d6","P2":"#eb6834","P3":"#1baf7a","prob":"0.25"}

def series(prod,metric,stratum):
	"""DataFrame indexed by lead (0-7) with value, lo, hi."""
	if prod=="V1":
		d=V1[V1.metric==(metric if metric in ["roc","bss","roc_minus_clim"] else "rule50_" + metric)]
	elif prod=="P2" and metric not in ["roc","bss"]:
		d=A[(A.rule=="Tuned k (regional)")&(A.metric==metric)]
	else:
		base="Ecoregion" if prod=="P3" else "Zero"
		d=Q[(Q.baseline==base)&(Q.metric==(metric if metric in ["roc","bss","roc_minus_clim"] else "rule50_" + metric))]
	return d[d.stratum==stratum].set_index("lead")[["value","lo","hi"]].sort_index()

strata=[("All","All surveys"),("El Nino","El Niño"),("non-El Nino","Non-El Niño")]+[((r + "|El Nino") if EN else r,rlab[r] + (", El Niño" if EN else "")) for r in bleach_regions] if REG else [("All","All surveys"),("El Nino","El Niño"),("non-El Nino","Non-El Niño")]
ylims={"roc":(0.5,1),"bss":(-0.6,0.8),"sedi":(-0.2,1),"hit_rate":(0,1),"false_alarm_rate":(0,1),"false_alarm_ratio":(0,1),"freq_bias":(0,2)}
fig,axs=plt.subplots(len(strata),7,figsize=(WIDTH,1.55*len(strata)),sharex=True)
L=np.arange(0,8)
for r,(st,stl) in enumerate(strata):
	for c,(m,ml) in enumerate(cols):
		ax=axs[r,c]
		for j,p in enumerate(prods):
			if p=="P2" and m in ["roc","bss"]:
				continue
			d=series(p,m,st).reindex(L)
			c_=pcol["prob"] if m in ["roc","bss"] else pcol[p]
			dx=0 if m in ["roc","bss"] else (j-0.5)*0.12
			if CI:
				ax.fill_between(L,d.lo,d.hi,color=c_,alpha=0.12,lw=0)
			ax.plot(L+dx,d.value,"-",color=c_,lw=0.9)
			#Filled markers: significant against random forecasts (56: above the 97.5th percentile of 1000 year-shuffled
			#forecasts; BSS and SEDI also > 0), hollow: not; H, F, FAR, bias have no test (filled)
			if m in ["roc","bss","sedi"]:
				key=m if m!="sedi" else "sedi_" + p
				sig=np.array([bool(SH.significant.get((st,l,key),False)) and (m=="roc" or d.value.get(l,np.nan)>0) for l in L])
			else:
				sig=np.ones(len(L),bool)
			ax.scatter(L+dx,d.value,s=6,color=c_,zorder=3,facecolors=np.where(sig,c_,"white"),linewidths=0.7)
		if not REG and not T20:
			v=series("V1",m,st).reindex(L)
			ax.plot(L,v.value,":",color="0.4",lw=0.9)
		if m=="roc":
			cl=series("P1",m,st)
			if -1 in cl.index:
				ax.axhline(cl.loc[-1,"value"],color=pcol["prob"],ls="--",lw=0.6)
		ax.axhline({"bss":0,"sedi":0,"freq_bias":1}.get(m,np.nan),color="0.6",lw=0.5)
		ax.set_ylim(*ylims[m])
		ax.set_xticks([0,1,4,7])
		ax.tick_params(labelsize=6)
		ax.spines[["top","right"]].set_visible(False)
		if r==0:
			ax.set_title(ml,fontsize=6.5,pad=9)
		if r==len(strata)-1:
			ax.set_xlabel("Lead (months)",fontsize=6.5)
		if c==0:
			ax.set_ylabel(stl + "\nn = " + format(NOBS[st][0],",") + " (" + format(NOBS[st][1],",") + " ≥ " + str(THR) + "%)",fontsize=6)
for i in range(len(strata)):
	axs[i,0].text(-0.55,1.04,"abcdefghijkl"[i],transform=axs[i,0].transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h=[Line2D([],[],color=pcol["prob"],marker="o",ms=3,lw=0.9)]+[Line2D([],[],color=pcol[p],marker="o",ms=3,lw=0.9) for p in prods]+([] if REG or T20 else [Line2D([],[],color="0.4",ls=":",lw=0.9)])
fig.legend(h,["Forecast probability (both products)"]+list(prods.values())+([] if REG or T20 else ["Coracle v1, 50% agreement"]),loc="upper center",ncol=4,frameon=False,fontsize=6.5)
fig.tight_layout(rect=(0,0,1,1-0.25/len(strata)),h_pad=0.4,w_pad=0.3)
os.makedirs(FIG,exist_ok=True)
fig.savefig(FIG + "bleaching_products" + SUF + SIGSUF + ".png",dpi=300)
print("Saved " + FIG + "bleaching_products" + SUF + SIGSUF + ".png")

#Table: all surveys, leads 0 (observed DHW), 1, 4, 7
f=lambda v:"" if pd.isna(v) else format(v,".2f").replace("-","$-$")
body=[]
for st,stl in (strata if REG else strata[:1]):
	for p,pl in list(prods.items())+([] if REG or T20 else [("V1","Coracle v1, 50\\%")]):
		for m,ml in cols:
			if p=="P2" and m in ["roc","bss"]:
				continue
			d=series(p,m,st)
			cells=[(stl.replace("&","\\&") + ", " if REG else "") + pl.replace("%","\\%") if m=="roc" or (p=="P2" and m=="sedi") else "",ml]
			for l in [0,1,4,7]:
				cells.append(f(d.value.get(l)) + " (" + f(d.lo.get(l)) + "--" + f(d.hi.get(l)) + ")" if l in d.index else "")
			body.append(" & ".join(cells) + " \\\\")
		body.append("\\hline")
caption=("Hindcast skill of the bleaching ($\\geq$ " + str(THR) + "\\%) forecast products, specification " + SPEC.replace("_","\\_") +
	" (leave-one-year-out impact models; 1000 realisations = hindcast member $\\times$ parameter draw), all validation "
	"surveys" + (" and per region (Coral Triangle = S + NE; all years)" if REG else "") + ". 50\\% agreement: $\\geq$ 50\\% of realisations predict $\\geq$ " + str(THR) + "\\% heat-driven bleaching (zero-DHW "
	"baseline); tuned k (regional): agreement level tuned per lead and region (Great Barrier Reef, Caribbean, Coral Triangle, other regions pooled) to frequency bias 1 (leave-one-year-out). ROC area and Brier skill score (against the leave-one-year-out base rate) "
	"refer to the realisation fraction (shared by the first two products). Coracle v1: global model with latitude "
	"interaction, Coracle surveys only. Lead 0: observed DHW. 95\\% intervals from resampling survey years.")
tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{19cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{llllll}
\hline
Product & Metric & Lead 0 (observed) & Lead 1 & Lead 4 & Lead 7 \\
\hline
""" + "\n".join(body) + r"""
\end{tabular}
\end{minipage}
\end{document}
"""
os.makedirs("tables",exist_ok=True)
name="tables/bleaching_products_" + SPEC + SUF + ("_t" + str(THR) if T20 else "") + SIGSUF
open(name + ".tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
for ext in ["aux","log"]:
	os.remove(name + "." + ext)
print("Saved " + name + ".{tex,pdf,jpg}")
