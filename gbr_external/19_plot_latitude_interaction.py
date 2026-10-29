import os
import sys
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

#Plan Stage 2a outputs from 18 (data/model_outputs/latitude_interaction.csv):
# figs/latitude_interaction.png: DHW x |lat| coefficient +- 95% CI per fit (A global samples, B regions, C ecoregions,
#   D aerial sensitivities); x-axis clipped, clipped intervals end in an arrow
# tables/table_latitude_interaction.{tex,pdf,jpg}: all fits
#Run from inside gbr_external/ after 18.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()
R=pd.read_csv("data/model_outputs/latitude_interaction.csv")
R["group"]=R.set.str[0]
R["label"]=np.where(R.set.str.startswith("A "),R.set.str[2:] + ": " + R["sample"],R["sample"]).astype(str)
R["label"]=R.label.str.replace("_"," ").str.replace("<=","≤")
R.loc[R.set=="B GBR","label"]="GBR: " + R.loc[R.set=="B GBR","label"]
R=R[~((R.set=="A New baseline")&(R["sample"]=="without GBR")&R.duplicated(["set","sample"]))]
R=R.drop_duplicates(["set","sample"])

titles={"A":"Global samples","B":"Regions (new baseline)","C":"Ecoregions (new baseline)","D":"Aerial sensitivities (new baseline)"}
XL=(-2.0,2.0)
fig,axs=plt.subplots(1,2,figsize=(WIDTH,6.6),gridspec_kw=dict(width_ratios=[1,1]))
for ax,groups in zip(axs,[["A"],["B","C","D"]]):
	ylab=[]
	y=0
	for g in groups:
		d=R[R.group==g]
		ylab.append((y,titles[g],True))
		y+=1
		for _,r in d.iterrows():
			lo,hi=r.b_int-1.96*r.se_int,r.b_int+1.96*r.se_int
			col="#c0392b" if "New baseline" in r.set or g in "BCD" else "#2a78d6"
			ax.plot([max(lo,XL[0]),min(hi,XL[1])],[y,y],color=col,lw=1)
			if XL[0]<=r.b_int<=XL[1]:
				ax.plot(r.b_int,y,"o",color=col,ms=3,mfc=col if hi<0 or lo>0 else "white",mew=0.8)
			for edge,side in [(lo,0),(hi,1)]:
				if (side==0 and edge<XL[0]) or (side==1 and edge>XL[1]):
					ax.annotate("",xy=(XL[side],y),xytext=(XL[side]+(0.15 if side==0 else -0.15),y),arrowprops=dict(arrowstyle="->",color=col,lw=0.8))
			ylab.append((y,r.label,False))
			y+=1
		y+=0.5
	ax.axvline(0,color="0.5",lw=0.6)
	ax.set_xlim(*XL)
	ax.set_ylim(y-0.5,-0.8)
	ax.set_yticks([v for v,_,_ in ylab])
	ax.set_yticklabels([l for _,l,_ in ylab],fontsize=5.5)
	for t,(_,_,b) in zip(ax.get_yticklabels(),ylab):
		if b:
			t.set_fontweight("bold")
	ax.tick_params(axis="y",length=0)
	ax.set_xlabel("DHW × |lat| coefficient (% per °C-week per °)")
	ax.spines[["top","right","left"]].set_visible(False)
for i,ax in enumerate(axs):
	ax.text(-0.02,1.01,"ab"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.tight_layout()
os.makedirs("figs",exist_ok=True)
fig.savefig("figs/latitude_interaction.png",dpi=300)
print("Saved figs/latitude_interaction.png")

#Table
os.makedirs("tables",exist_ok=True)
f=lambda v,d=2:format(v,"." + str(d) + "f").replace("-","$-$")
tex_lab=lambda s:s.replace("_"," ").replace("≤","$\\leq$").replace("<=","$\\leq$").replace("&","\\&").replace("%","\\%")
body=[]
for g in "ABCD":
	body.append("\\multicolumn{8}{l}{\\textbf{" + titles[g] + "}} \\\\")
	for _,r in R[R.group==g].iterrows():
		body.append(" & ".join(["\\quad " + tex_lab(r.label),format(int(r.n_used),","),format(int(r.n_sites),","),str(int(r.n_years)),
			f(r.lat_min,1) + "--" + f(r.lat_max,1),f(r.b_DHW) + " (" + f(r.se_DHW) + ")",f(r.b_int,3) + " (" + f(r.se_int,3) + ")",
			r.se_method.replace("conley200","Conley 200 km").replace("year_cluster","year").replace("hetero","robust")]) + " \\\\")
caption=("Latitude interaction of the bleaching impact model. Percent bleached $\\sim$ DHW + DHW $\\times$ $|$latitude$|$ "
	"$|$ site + year + ecoregion $\\times$ month fixed effects, fitted to: global samples (Coracle Population-level surveys, "
	"and the new baseline = Coracle + Great Barrier Reef transects, RHIS and aerial surveys), with and without the GBR, "
	"with region-balanced weights (each region the same total weight) and leaving out one region at a time; each region "
	"and the GBR by data type; each ecoregion with $\\geq$ 200 surveys used and a latitude range $\\geq$ 3$^\\circ$; and "
	"aerial sensitivities (aerial classes 30--60 / $>$ 60\\% set to the in-water medians; aerial reefs $\\leq$ 10 km). "
	"DHW: slope at the equator (\\% per $^\\circ$C-week); DHW $\\times$ $|$lat$|$: change of the slope per degree of "
	"latitude; standard errors in brackets (Conley 200 km; clustered by survey year or heteroskedasticity-robust where "
	"the Conley matrix is not positive definite).")
header="Sample & Obs. & Sites & Years & $|$lat$|$ ($^\\circ$) & DHW & DHW $\\times$ $|$lat$|$ & SE \\\\"
tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{19cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{lrrrlrrl}
\hline
""" + header + r"""
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
open("tables/table_latitude_interaction.tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/table_latitude_interaction.tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/table_latitude_interaction.pdf","tables/table_latitude_interaction"],check=True)
for ext in ["aux","log"]:
	os.remove("tables/table_latitude_interaction." + ext)
print("Saved tables/table_latitude_interaction.{tex,pdf,jpg}")
