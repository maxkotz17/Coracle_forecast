import os
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from figstyle import WIDTH,apply as apply_figstyle
apply_figstyle()

#Shared figure and table of the past-only validation (106 bleaching, 107 DHW; layout of 102 after): one row per start year,
#columns ROC / SEDI / H / F / false alarm ratio / frequency bias by lead, solid = forecast systems, dashed = their climatologies
#(per lead: with PAST_ONLY_TEST "init" the test sample changes with lead, so the climatology is scored on each lead's sample).

COLS=[("roc","ROC area"),("sedi","SEDI"),("hit_rate","Hit rate H"),("false_alarm_rate","False alarm rate F"),
	("false_alarm_ratio","False alarm ratio"),("freq_bias","Frequency bias")]
YLIMS={"roc":(0.3,1),"sedi":(-0.5,1),"hit_rate":(0,1),"false_alarm_rate":(0,1),"false_alarm_ratio":(0,1),"freq_bias":(0,3)}

def row_figure(R,rows,variants,X,row_label,fn,xticklabels=None,clim_label="Climatology (same rule)"):
	"""R: scores (columns row, variant, lead, metrics); rows: row keys in order; variants: (variant, clim variant, colour, label);
	X: leads on the x axis; row_label(row) -> (bold title, detail text)."""
	fig,axs=plt.subplots(len(rows),len(COLS),figsize=(WIDTH,0.95*len(rows)+0.5),sharex=True,squeeze=False)
	for i,rk in enumerate(rows):
		d0=R[R.row==rk]
		for j,(mm,ml) in enumerate(COLS):
			ax=axs[i,j]
			ax.set_ylim(*YLIMS[mm])
			ax.set_xticks(X)
			ax.set_xticklabels(xticklabels or [str(x) for x in X],fontsize=5)
			ax.tick_params(labelsize=5.5,length=2)
			ax.spines[["top","right"]].set_visible(False)
			if i==0:
				ax.set_title(ml,fontsize=6.5,pad=4)
			if i==len(rows)-1:
				ax.set_xlabel("Forecast lead month",fontsize=6)
			ax.grid(axis="y",color="0.92",lw=0.5)
			ax.axhline({"sedi":0,"freq_bias":1,"roc":0.5}.get(mm,np.nan),color="0.6",lw=0.5)
			for v,vc,c,_ in variants:
				for vv,ls,mk in [(v,"-","o")]+([(vc,"--",None)] if vc else []):
					d=d0[d0.variant==vv].copy()
					if not len(d):
						continue
					d["lead"]=d.lead.astype(int)
					d=d.set_index("lead").reindex(X)
					ax.plot(X,d[mm],ls,color=c,lw=0.8 if mk else 0.6,marker=mk,ms=1.8,zorder=2 if mk else 1)
	fig.legend([Line2D([],[],color=c,lw=0.8,marker="o",ms=2.5) for _,_,c,_ in variants]+[Line2D([],[],color="0.3",ls="--",lw=0.6)],
		[l for _,_,_,l in variants]+[clim_label],loc="upper center",ncol=min(len(variants)+1,3),frameon=False,fontsize=6.3)
	top=0.3+0.12*((len(variants)+1+2)//3-1)
	fig.tight_layout(rect=(0.115,0,1,1-top/fig.get_figheight()),h_pad=0.4,w_pad=0.3)
	for i,rk in enumerate(rows):
		title,detail=row_label(rk)
		p=axs[i,0].get_position()
		fig.text(0.008,(p.y0+p.y1)/2,title,fontsize=7,fontweight="bold",ha="left",va="bottom")
		fig.text(0.008,(p.y0+p.y1)/2-0.003,detail,fontsize=5.3,ha="left",va="top",linespacing=1.15)
	os.makedirs(os.path.dirname(fn),exist_ok=True)
	fig.savefig(fn,dpi=300)
	plt.close(fig)
	print("Saved",fn)

def fmt(v):
	return "" if pd.isna(v) else format(v,".2f").replace("-","$-$")

def latex_table(name,caption,colspec,header,body,width="25cm"):
	"""Standalone LaTeX table -> name.{tex,pdf,jpg} (memory: diagnostic tables as tex/pdf/jpg)."""
	tex=(r"""\documentclass[border=12pt]{standalone}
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
""")
	open(name + ".tex","w").write(tex)
	d=os.path.dirname(name)
	subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory",d,name + ".tex"],check=True,stdout=subprocess.DEVNULL)
	subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
	for ext in ["aux","log"]:
		os.remove(name + "." + ext)
	print("Saved " + name + ".{tex,pdf,jpg}")
