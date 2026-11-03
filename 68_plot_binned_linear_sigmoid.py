import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()

#Figure and table of 67 (v2 baseline, fixed effects as 53): per coral reef province, binned fixed-effects coefficients
#(relative to the lowest bin, at the bin's mean DHW, 95% CI; bar = bin extent), the linear and the sigmoid fit on the
#same surveys (relative to the reference bin's mean DHW, 95% bands), with the number of surveys, the within R2 of both fits and
#Delta BIC = BIC(sigmoid) - BIC(linear) under the region name (negative favours the sigmoid). Below each panel:
#histogram of the survey DHW (log scale), dotted = bin edges. Regions: groups of MEOW provinces (63, user 2026-10-30).
#Global model first, then the regions in order of decreasing number of surveys. Second figure: pooled Coral Triangle and its two
#parts (southern / northern & eastern; separate models since 2026-10-30).
#Outputs: figs/hindcast_validation/binned_linear_sigmoid.png, binned_linear_sigmoid_ct_split.png,
#tables/binned_linear_sigmoid.{tex,pdf,jpg}. Run locally after 67.

B=pd.read_csv("model_outputs/shape/binned.csv")
F=pd.read_csv("model_outputs/shape/fits.csv").set_index("group")
C=pd.read_csv("model_outputs/shape/curves.csv")
H=pd.read_csv("model_outputs/shape/dhw.csv")
#Global model first, then the coral reef provinces in order of decreasing number of surveys (user 2026-10-30)
order=["Global"] + list(F.loc[["Caribbean","CT_S","CT_NE","Western_Indian_Ocean","GBR","SW_Pacific","Red_Sea","NW_Pacific"]].n.sort_values(ascending=False).index)
labels={"Global":"Global","Caribbean":"Tropical Atlantic","Coral_Triangle":"Coral Triangle","Western_Indian_Ocean":"Western Indian Ocean",
	"GBR":"Great Barrier Reef","SW_Pacific":"SW Pacific & E Indo-Pacific","Red_Sea":"Red Sea & Arabia","NW_Pacific":"NW Pacific",
	"CT_S":"Southern Coral Triangle","CT_NE":"N. & E. Coral Triangle"}
colors={"Global":"k","Caribbean":"#2a78d6","Coral_Triangle":"#eb6834","Western_Indian_Ocean":"#1baf7a","GBR":"#e87ba4",
	"SW_Pacific":"#6250d6","Red_Sea":"#c0392b","NW_Pacific":"#8c6d31","CT_S":"#c4501c","CT_NE":"#f2a46b"}
#x axis per panel: 99th percentile of the panel's survey DHW, rounded up to an even number, at least 12
xmax=lambda g:max(12,2*int(np.ceil(H[H.group==g].DHW.quantile(0.99)/2)))

def panel(ax,hx,g):
	"""Binned, linear and sigmoid fits of group g, histogram of its survey DHW below."""
	XMAX=xmax(g)
	hb=np.arange(0,XMAX+0.5,0.5)
	c=colors[g]
	f=F.loc[g]
	cv=C[(C.group==g)&(C.DHW<=XMAX)]
	ax.fill_between(cv.DHW,cv.lin_lo,cv.lin_hi,color=c,alpha=0.08,lw=0)
	ax.plot(cv.DHW,cv.lin,color=c,lw=0.9,ls="--")
	ax.fill_between(cv.DHW,cv.sig_lo,cv.sig_hi,color=c,alpha=0.15,lw=0)
	ax.plot(cv.DHW,cv.sig,color=c,lw=1.2)
	d=B[B.group==g]
	ax.errorbar(d.dhw_mean,d.estimate,yerr=1.96*d.se,fmt="o",color=c,ms=3,lw=0.9,capsize=1.5,zorder=3)
	ax.hlines(d.estimate,d.lo,np.minimum(d.hi,XMAX),color=c,lw=0.5,alpha=0.5)
	for e in d.hi.values[:-1]:
		hx.axvline(e,color="k",lw=0.5,ls=":")
		ax.axvline(e,color="0.85",lw=0.4,ls=":",zorder=0)
	hx.hist(H[H.group==g].DHW.clip(upper=XMAX-1e-6),bins=hb,color=c,alpha=0.6,lw=0)
	hx.set_yscale("log")
	hx.set_ylim(0.8,2e4)
	hx.set_yticks([1,100,10000])
	hx.set_yticklabels(["1","10²","10⁴"],fontsize=5.5)
	hx.spines[["top","right"]].set_visible(False)
	ax.axhline(0,color="0.6",lw=0.5)
	ax.set_xlim(0,XMAX)
	ax.set_ylim(-15,92)
	ax.tick_params(labelbottom=False)
	ax.text(0.03,0.95,labels[g],transform=ax.transAxes,fontsize=7,va="top",color=c)
	ax.text(0.03,0.82,"n = " + format(int(f.n),",") + ", ΔBIC = " + format(f.dBIC,".0f").replace("-","−") + "\nwithin R² = "
		+ format(f.wr2_lin,".2f") + " (lin.), " + format(f.wr2_sig,".2f") + " (sig.)",transform=ax.transAxes,fontsize=6,va="top",color="0.25",linespacing=1.3)
	ax.spines[["top","right"]].set_visible(False)

def figure(groups,ncol,out,height):
	"""Panels of groups in rows of ncol (fit panel over histogram), shared legend."""
	nrow=-(-len(groups)//ncol)
	hr=[]
	for r in range(nrow):
		hr+=[3,1] + ([0.55] if r<nrow-1 else [])
	fig=plt.figure(figsize=(WIDTH,height))
	gs=fig.add_gridspec(len(hr),ncol,height_ratios=hr,hspace=0.12,wspace=0.3)
	for k,g in enumerate(groups):
		row=3*(k//ncol)
		ax=fig.add_subplot(gs[row,k%ncol])
		hx=fig.add_subplot(gs[row+1,k%ncol],sharex=ax)
		panel(ax,hx,g)
		if k%ncol==0:
			ax.set_ylabel("Coral bleaching (%)")
			hx.set_ylabel("Surveys",fontsize=6)
		if k>=len(groups)-ncol:
			hx.set_xlabel("DHW (°C-weeks)")
		ax.text(-0.02,1.03,"abcdefghij"[k],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
	h=[Line2D([],[],ls="",marker="o",color="0.3",ms=4),Line2D([],[],color="0.3",ls="--",lw=0.9),Line2D([],[],color="0.3",lw=1.2)]
	fig.legend(h,["Binned model (95% CI; bar = bin extent)","Linear model","Sigmoid model (95% CI)"],loc="upper center",
		ncol=3,frameon=False)
	fig.subplots_adjust(left=0.07 if ncol>=4 else 0.1,right=0.99,top=0.93 if nrow>1 else 0.87,bottom=0.08 if nrow>1 else 0.14)
	fig.savefig(out,dpi=300)
	print("Saved " + out)

figure(order,3,"figs/hindcast_validation/binned_linear_sigmoid.png",7.4)
figure(["Coral_Triangle","CT_S","CT_NE"],3,"figs/hindcast_validation/binned_linear_sigmoid_ct_split.png",3.0)

#Table: sample size and both fits per group
fm=lambda v,d=2:format(v,"." + str(d) + "f").replace("-","$-$")
body=[]
for g in order + ["Coral_Triangle"]:
	f=F.loc[g]
	sig=(fm(f.A,1) + (" (fixed)" if f.A_fixed else " (" + fm(f.A_se,1) + ")") + " & " + fm(f.x0,1) + " (" + fm(f.x0_se,1) + ") & "
		+ fm(f.s,2) + " (" + fm(f.s_se,2) + ")")
	if f.A_se>1000:
		sig=fm(f.A,1) + " (--) & " + fm(f.x0,1) + " (--) & " + fm(f.s,2) + " (--)"
	body.append(" & ".join([labels[g].replace("&","\\&"),format(int(f.n),","),str(int(f.sites)),str(int(f.years)),str(int(f.n_dhw4)),str(int(f.n_dhw8)),
		fm(f.b) + " (" + fm(f.b_se) + ")",sig,fm(f.dBIC,1)]) + " \\\\")
caption=("Shape of the DHW--bleaching relationship per coral reef province (v2 baseline: Coracle population surveys and GBR "
	"transect, RHIS and aerial surveys, targeted exclusions; fixed effects site + year + ecoregion $\\times$ month). "
	"Linear: $b\\,$DHW; sigmoid: $A/(1+\\exp(-(\\mathrm{DHW}-x_0)/s))$, $0 \\leq A \\leq 100$. Standard errors in brackets "
	"(Conley 200 km; Great Barrier Reef clustered by year; year clusters where the Conley matrix is not positive definite); "
	"-- = sigmoid not identified (flat relationship). $\\Delta$BIC = BIC(sigmoid) $-$ BIC(linear) from the residual sums "
	"of squares (negative favours the sigmoid; Gaussian iid likelihood, so it ignores the spatial and within-year "
	"correlation of the residuals). Coral reef provinces: groups of MEOW provinces; the Coral Triangle is also fitted in its southern "
	"and northern \\& eastern parts.")
tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{21cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{lrrrrrrrrrr}
\hline
Region & Obs. & Sites & Years & DHW $\geq$ 4 & DHW $\geq$ 8 & Linear $b$ & Sigmoid $A$ & $x_0$ & $s$ & $\Delta$BIC \\
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
open("tables/binned_linear_sigmoid.tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/binned_linear_sigmoid.tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/binned_linear_sigmoid.pdf","tables/binned_linear_sigmoid"],check=True)
for ext in ["aux","log"]:
	subprocess.run(["rm","-f","tables/binned_linear_sigmoid." + ext])
print("Saved tables/binned_linear_sigmoid.{tex,pdf,jpg}")
