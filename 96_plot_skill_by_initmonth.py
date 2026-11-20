import os
import subprocess
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
apply_figstyle()

#SI variant of 78's skill_scores_dhw.png by calendar initialisation month (user 2026-11-09): DHW >= 4 skill scores of the
#50% agreement and tuned-k rules vs the flat leave-one-year-out climatology, columns as 78 (ROC area, SEDI, H, F, false
#alarm ratio, frequency bias), rows lead months 1, 4, 7, x axis = initialisation month (all hindcast years, all reef
#cells of the forecast provinces). Input: 76 initmonth (data/skill/dhw_vs_clim_tm.csv, per TARGET calendar month);
#init month m at lead L verifies in target month m + L - 1. k is tuned per province and lead over all months (as 78),
#so the bias of the tuned rule varies by month. Dashed: the climatology (same rule, its own k) of that month. Filled
#markers (ROC, SEDI): significantly better than the climatology (paired year-swap permutation, one-sided 95th
#percentile; SEDI also > 0); H, F, FAR and bias have no test.
#Since 2026-11-20 (user) on the leave-5-years-out (L5YO) bias-adjusted DHW hindcasts with leave-one-year-out k and climatology (76 fit=l5yo initmonth).
#Usage: python 96_plot_skill_by_initmonth.py -> figs/hindcast_validation/v2_mixed/l5yo/skill_scores_dhw_initmonth.png,
#tables/skill_scores_dhw_initmonth_l5yo.{tex,pdf,jpg}

FIG="figs/hindcast_validation/v2_mixed/l5yo/"     #next to 78's l5yo/skill_scores_dhw.png
cols=[("roc","ROC area"),("sedi","SEDI"),("hit_rate","Hit rate H"),("false_alarm_rate","False alarm rate F"),
	("false_alarm_ratio","False alarm ratio"),("freq_bias","Frequency bias")]
rules={"P1":"50% agreement","P2":"Tuned k"}
rcol={"P1":"#2a78d6","P2":"#eb6834","roc":"0.25"}
ylims={"roc":(0.5,1),"sedi":(-0.2,1),"hit_rate":(0,1),"false_alarm_rate":(0,0.3),"false_alarm_ratio":(0,1),"freq_bias":(0,2)}
LEADS=[1,4,7]
MON="JFMAMJJASOND"
X=np.arange(1,13)

def key(m,r):
	if m=="roc":
		return "roc"
	if m=="sedi":
		return {"P1":"sedi","P2":"sedi_k"}[r]
	return m + "_" + r

T=pd.read_csv("data/skill/l5yo/dhw_vs_clim_tm.csv")
T["tm"]=T.stratum.str[2:].astype(int)
def series(m,r,lead):
	"""Rows of metric m / rule r at this lead, indexed by initialisation month."""
	d=T[(T.metric==key(m,r))&(T.lead==lead)].copy()
	d["init"]=(d.tm-1-(lead-1))%12+1
	return d.set_index("init").reindex(X)

fig,axs=plt.subplots(len(LEADS),len(cols),figsize=(WIDTH,1.6*len(LEADS)+0.3),sharex=True)
for i,lead in enumerate(LEADS):
	for j,(m,ml) in enumerate(cols):
		ax=axs[i,j]
		for k,r in enumerate(["roc"] if m=="roc" else list(rules)):
			d=series(m,"P1" if r=="roc" else r,lead)
			c=rcol[r]
			dx=0 if m=="roc" else (k-0.5)*0.2
			if m in ["roc","sedi"]:
				sig=d.significant.astype("boolean").fillna(False).values.astype(bool)&((d.value>0).values if m=="sedi" else True)
			else:
				sig=np.ones(len(X),bool)
			ax.plot(X+dx,d.value,"-",color=c,lw=0.9)
			ax.scatter(X+dx,d.value,s=6,color=c,zorder=3,facecolors=np.where(sig,c,"white"),linewidths=0.7)
			ax.plot(X+dx,d.clim,"--",color=c,lw=0.6,zorder=0)
		ax.axhline({"sedi":0,"freq_bias":1}.get(m,np.nan),color="0.6",lw=0.5)
		ax.set_ylim(*ylims[m])
		ax.set_xticks(X)
		ax.set_xticklabels(list(MON),fontsize=5.5)
		ax.tick_params(labelsize=6)
		ax.spines[["top","right"]].set_visible(False)
		ax.grid(axis="y",color="0.92",lw=0.5)
		if i==0:
			ax.set_title(ml,fontsize=6.5,pad=4)
		if i==len(LEADS)-1:
			ax.set_xlabel("Initialisation month",fontsize=6.5)
		if j==0:
			ax.set_ylabel("Lead month " + str(lead),fontsize=6)
	axs[i,0].text(-0.5,1.04,"abc"[i],transform=axs[i,0].transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h=[Line2D([],[],color=rcol["roc"],marker="o",ms=3,lw=0.9)]+[Line2D([],[],color=rcol[r],marker="o",ms=3,lw=0.9) for r in rules]+[Line2D([],[],color="0.3",ls="--",lw=0.6)]
fig.legend(h,["Forecast probability (both rules)"]+list(rules.values())+["Climatology"],loc="upper center",ncol=len(rules)+2,frameon=False,fontsize=6.5)
fig.tight_layout(rect=(0,0,1,0.94),h_pad=0.5,w_pad=0.3)
os.makedirs(FIG,exist_ok=True)
fn=FIG + "skill_scores_dhw_initmonth.png"
fig.savefig(fn,dpi=300)
print("Saved",fn)

#Table: ROC area and SEDI of both rules by initialisation month and lead (climatology in brackets, * significant)
f=lambda v:"" if pd.isna(v) else format(v,".2f").replace("-","$-$")
cell=lambda d,mo:f(d.value.get(mo)) + " (" + f(d.clim.get(mo)) + ")" + ("$^*$" if bool(d.significant.get(mo,False)) and (d.value.get(mo,0)>0) else "")
mets=[("roc","roc","ROC"),("sedi","P1","SEDI 50\\%"),("sedi","P2","SEDI k")]
body=[]
for mo in X:
	cells=[pd.Timestamp(2000,mo,1).strftime("%B")]
	for lead in LEADS:
		cells+=[cell(series(m,"P1" if r=="roc" else r,lead),mo) for m,r,_ in mets]
	body.append(" & ".join(cells) + " \\\\")
hdr1=" & " + " & ".join("\\multicolumn{3}{c}{Lead month " + str(l) + "}" for l in LEADS)
hdr2="Initialisation month & " + " & ".join(ml for l in LEADS for _,_,ml in mets)
caption=("Hindcast skill for DHW $\\geq$ 4 at all reef cells of the forecast coral reef provinces by calendar initialisation "
	"month (target months to April 2026, all hindcast years; leave-5-years-out bias adjustment): ROC area of the forecast probability and SEDI of the 50\\% "
	"agreement rule and of the rule tuned per coral reef province and lead to frequency bias 1 (leave-one-year-out, all "
	"months). Values (flat leave-one-year-out climatology, same rule); $^*$ significantly better than the climatology "
	"(paired year-swap permutation, one-sided 5\\%).")
tex=(r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{24cm}
\captionof{table}{""" + caption + r"""}
\centering
\scriptsize
\begin{tabular}{l""" + "c"*(3*len(LEADS)) + r"""}
\hline
""" + hdr1 + r""" \\
""" + hdr2 + r""" \\
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
""")
os.makedirs("tables",exist_ok=True)
name="tables/skill_scores_dhw_initmonth_l5yo"
open(name + ".tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
for ext in ["aux","log"]:
	os.remove(name + "." + ext)
print("Saved " + name + ".{tex,pdf,jpg}")
