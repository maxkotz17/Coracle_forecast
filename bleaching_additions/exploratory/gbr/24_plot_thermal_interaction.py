import os
import sys
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

#Outputs of 23 (data/model_outputs/thermal_interaction.csv): DHW x z coefficient (z = standardised |latitude|, DHW SD
#1985-2004, hotspot SD 1985-2004; change of the DHW slope in % per DHW per SD) +- 95% CI, one column per variable, rows =
#global samples and the 8 regions (new baseline); filled = CI excludes 0; x-axis clipped (arrows).
# figs/thermal_interaction.png, tables/table_thermal_interaction.{tex,pdf,jpg}
#Run from inside bleaching_additions/exploratory/gbr/ after 23.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"../../..")
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()
R=pd.read_csv("data/model_outputs/thermal_interaction.csv")
vars_={"abs_lat":"|latitude|","dhw_std":"DHW SD 1985-2004","hotspot_std":"Hotspot SD 1985-2004"}
rows=[("Coracle","Global","Coracle: global"),("New baseline","Global","New baseline: global"),
	("New baseline","Global (region-balanced)","New baseline: global, region-balanced")]
regs=["Caribbean","Coral_Triangle","East_Africa","Eastern_Indo_Pacific","GBR","Other","Red_Sea","SW_Pacific"]
rlab={"Caribbean":"Caribbean","Coral_Triangle":"Coral Triangle","East_Africa":"East Africa","Eastern_Indo_Pacific":"Eastern Indo-Pacific",
	"GBR":"Great Barrier Reef","Other":"Other reefs","Red_Sea":"Red Sea","SW_Pacific":"SW Pacific"}
rows+= [("New baseline",r,rlab[r]) for r in regs]
XL=(-6,6)
fig,axs=plt.subplots(1,3,figsize=(WIDTH,3.2),sharey=True)
for ax,(v,vl) in zip(axs,vars_.items()):
	for i,(s,r,lab) in enumerate(rows):
		d=R[(R["sample"]==s)&(R.region==r)&(R.variable==v)]
		if not len(d):
			continue
		d=d.iloc[0]
		lo,hi=d.b_int-1.96*d.se_int,d.b_int+1.96*d.se_int
		c="#2a78d6" if s=="Coracle" else ("k" if r.startswith("Global") else "#c0392b")
		ax.plot([max(lo,XL[0]),min(hi,XL[1])],[i,i],color=c,lw=1)
		if XL[0]<=d.b_int<=XL[1]:
			ax.plot(d.b_int,i,"o",color=c,ms=3,mfc=c if (hi<0 or lo>0) else "white",mew=0.8)
		for edge,side in [(lo,0),(hi,1)]:
			if (side==0 and edge<XL[0]) or (side==1 and edge>XL[1]):
				ax.annotate("",xy=(XL[side],i),xytext=(XL[side]+(0.6 if side==0 else -0.6),i),arrowprops=dict(arrowstyle="->",color=c,lw=0.8))
	ax.axvline(0,color="0.5",lw=0.6)
	ax.axhline(2.5,color="0.85",lw=0.5)
	ax.set_xlim(*XL)
	ax.set_title(vl,fontsize=7)
	ax.set_xlabel("DHW × z (% per °C-week per SD)")
	ax.spines[["top","right","left"]].set_visible(False)
	ax.tick_params(axis="y",length=0)
axs[0].set_yticks(range(len(rows)))
axs[0].set_yticklabels([l for _,_,l in rows],fontsize=6)
axs[0].set_ylim(len(rows)-0.5,-0.7)
for i,ax in enumerate(axs):
	ax.text(-0.02,1.04,"abc"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.tight_layout()
os.makedirs("figs",exist_ok=True)
fig.savefig("figs/thermal_interaction.png",dpi=300)
print("Saved figs/thermal_interaction.png")

os.makedirs("tables",exist_ok=True)
f=lambda v,d=2:format(v,"." + str(d) + "f").replace("-","$-$")
body=[]
for s,r,lab in rows:
	cells=[lab.replace("Global","global") if False else lab]
	n=R[(R["sample"]==s)&(R.region==r)].n_used
	cells.append(format(int(n.iloc[0]),",") if len(n) else "")
	for v in vars_:
		d=R[(R["sample"]==s)&(R.region==r)&(R.variable==v)]
		cells.append(f(d.b_int.iloc[0]) + " (" + f(d.se_int.iloc[0]) + ")" if len(d) else "")
	body.append(" & ".join(cells) + " \\\\")
caption=("Thermal history vs latitude as the modifier of bleaching sensitivity. Percent bleached $\\sim$ DHW + DHW $\\times$ z "
	"$|$ site + year + ecoregion $\\times$ month fixed effects, with z = $|$latitude$|$, the standard deviation of monthly "
	"DHW 1985--2004, or the standard deviation of daily hotspots (SST $-$ MMM) 1985--2004 (Coracle site variables; new "
	"Great Barrier Reef sites: same recipe at the nearest forecast location), each standardised over the new-baseline "
	"surveys (coefficient: change of the DHW slope in \\% per $^\\circ$C-week per standard deviation). Samples: Coracle "
	"and the new baseline (Coracle + GBR transects, RHIS and aerial surveys) globally, with region-balanced weights, and "
	"per region. Standard errors in brackets (Conley 200 km; Great Barrier Reef clustered by survey year).")
header="Sample & Obs. & $|$latitude$|$ & DHW SD & Hotspot SD \\\\"
tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{15cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{lrrrr}
\hline
""" + header + r"""
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
open("tables/table_thermal_interaction.tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/table_thermal_interaction.tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/table_thermal_interaction.pdf","tables/table_thermal_interaction"],check=True)
for ext in ["aux","log"]:
	os.remove("tables/table_thermal_interaction." + ext)
print("Saved tables/table_thermal_interaction.{tex,pdf,jpg}")
