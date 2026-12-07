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

#SI skill-score figures and tables (user 2026-12-06), one layout for all: columns anomaly correlation | ROC area | SEDI | hit rate | false alarm rate | false alarm ratio |
#frequency bias; 50% rule (blue) and tuned k (orange); anomaly correlation and ROC area do not depend on the rule (grey). Dashed: climatology with the same rule (none for the
#anomaly correlation, reference zero). Markers only where a test exists (anomaly correlation, ROC area, SEDI; strata with >= 5 years / seasons): filled = significant at the one-sided 5%
#level (skilltests.py); diamonds = the climatology never predicts an event (SEDI undefined), tested against no skill. Lead "Obs." = observed DHW through the impact models.
#  dhw4_pastonly, dhw4_leaveout, bleaching10_pastonly, bleaching10_leaveout, bleaching30_pastonly, bleaching30_leaveout: rows all / El Nino / non-El Nino
#  dhw4_leaveout_initmonth: rows lead months 1, 4, 7, x = initialisation month
#  bleaching30_leaveout_fe_variants: rows = treatments of the impact models' fixed effects (87)
#  bleaching30_comparison_2016-2024: tuned k of the past-only (red) and the leave-out (black) test on the same years, each with its climatology
#Bleaching >= 10%: five provinces; >= 30%: without the NW Pacific. Past-only: test years 2016-2024.
#Inputs: 76_dhw_skill (data/skill/dhw4/), 75 (model_outputs/v2_mixed/l5yo/[t30/]), 106 (model_outputs/past_only/t<T>/), 87.
#Usage: python 78_plot_skill_scores.py [name ...] -> figs/hindcast_validation/v2_mixed/skill/skill_scores_<name>.png, tables/skill_scores_<name>.{tex,pdf,jpg}

FIG="figs/hindcast_validation/v2_mixed/skill/"
os.makedirs(FIG,exist_ok=True)
COLS=[("anom_corr","Anomaly corr.",(-0.2,1)),("roc","ROC area",(0.5,1)),("sedi","SEDI",(-0.2,1)),("hit_rate","Hit rate",(0,1)),("false_alarm_rate","False alarm rate",(0,1)),
	("false_alarm_ratio","False alarm ratio",(0,1)),("freq_bias","Frequency bias",(0,2))]
FREE=("anom_corr","roc")
TESTED=("anom_corr","roc","sedi")
C50,CK,CF="#2a78d6","#eb6834","0.25"
STRATA=[("All","All"),("El Nino","El Niño"),("non-El Nino","Non-El Niño")]
D="data/skill/dhw4/"
LO="model_outputs/v2_mixed/l5yo/"
PO="model_outputs/past_only/"

def draw(ax,T,metric,X,P,c,dx):
	d=T[T.metric==metric].drop_duplicates("x").set_index("x").reindex(X)
	ax.plot(P+dx,d.value,"-",color=c,lw=0.9,zorder=2)
	if metric.split("_P")[0] in TESTED:
		ok=(d.significant.notna()&d.value.notna()).values
		f=d.significant.where(d.significant.notna(),False).astype(bool).values
		nv=(d.clim_never.astype(str)=="True").values if "clim_never" in d else np.zeros(len(d),bool)
		for mk,q in (("o",ok&~nv),("D",ok&nv)):
			ax.scatter((P+dx)[q],d.value.values[q],s=6 if mk=="o" else 7,marker=mk,color=c,facecolors=np.where(f[q],c,"white"),linewidths=0.7,zorder=3)
	return d.clim
def figure(name,rows,X,xlab,xtick,series=None,legend=None):
	"""rows: [(row label, frame with x, metric, value, clim, significant)]; series: [(colour, design)] for the comparison of two tests (tuned k only)."""
	X=np.asarray(X,float)
	P=np.where(X==0,-0.9,X)                 #observed-DHW point set apart from lead 1
	fig,axs=plt.subplots(len(rows),len(COLS),figsize=(WIDTH,1.45*len(rows)+0.55),sharex=True,squeeze=False)
	for i,(lab,T) in enumerate(rows):
		for j,(m,ml,yl) in enumerate(COLS):
			ax=axs[i,j]
			if series:
				for k,(c,des) in enumerate(series):
					cl=draw(ax,T[T.design==des],m if m in FREE else m + "_P2",X,P,c,(k-0.5)*0.12)
					if m!="anom_corr":
						ax.axhline(cl.dropna().iloc[0] if cl.notna().any() else np.nan,color=c,ls="--",lw=0.6,zorder=0)
			else:
				if m in FREE:
					cl=draw(ax,T,m,X,P,CF,0)
				else:
					c50=draw(ax,T,m + "_P1",X,P,C50,-0.06*(X[-1]-X[0])/7)
					cl=draw(ax,T,m + "_P2",X,P,CK,0.06*(X[-1]-X[0])/7)
				if m!="anom_corr":
					ax.plot(P,cl,color=CF if m in FREE else CK,ls="--",lw=0.6,zorder=1)
					if m not in FREE:
						ax.plot(P,c50,color=C50,ls="--",lw=0.6,zorder=1)
			ax.axhline({"sedi":0,"anom_corr":0,"freq_bias":1}.get(m,np.nan),color="0.6",lw=0.5,zorder=0)
			v=T[T.metric.str.startswith(m)].value
			lo=min(yl[0],np.floor(v.min()*5)/5) if m in ("sedi","anom_corr") and v.notna().any() else (np.floor(v.min()*10)/10 if m=="roc" and v.min()<yl[0] else yl[0])
			ax.set_ylim(lo,max(yl[1],np.ceil(v.max()*2)/2) if m=="freq_bias" else yl[1])
			ax.set_xticks(P)
			ax.set_xticklabels(xtick)
			ax.tick_params(labelsize=5.5,pad=1.5,length=2)
			ax.tick_params(axis="x",labelsize=4.3 if len(X)==12 else 5.2)
			ax.spines[["top","right"]].set_visible(False)
			ax.grid(axis="y",color="0.92",lw=0.5)
			if i==0:
				ax.set_title(ml,fontsize=6.5,pad=4)
		axs[i,0].set_ylabel(lab,fontsize=6)
		axs[i,0].text(-0.42,1.06,"abcdef"[i],transform=axs[i,0].transAxes,fontweight="bold",fontsize=LETTER,ha="right")
	ln=lambda c:Line2D([],[],color=c,lw=1.1)
	pt=lambda **k:Line2D([],[],color="0.3",lw=0,ms=3.2,**k)
	h,l=legend or ([ln(CF),ln(C50),ln(CK),Line2D([],[],color="0.3",ls="--",lw=0.6)],["Independent of the rule","50% rule","Tuned k","Climatology (same rule)"])
	h,l=h+[pt(marker="o"),pt(marker="o",mfc="white")],l+["p < 0.05","Not significant"]
	if not series and any(("clim_never" in T) and (T.clim_never.astype(str)=="True").any() for _,T in rows):
		h,l=h+[pt(marker="D",ms=3)],l+["Climatology never predicts events"]
	top=1-0.3/fig.get_figheight()
	fig.supxlabel(xlab,fontsize=6.5,y=0.06/fig.get_figheight())
	fig.legend(h,l,loc="upper center",ncol=len(h),frameon=False,fontsize=6,handlelength=1.5,columnspacing=1.1,handletextpad=0.5)
	fig.tight_layout(rect=(0,0,1,top),h_pad=0.6,w_pad=0.25)
	fig.savefig(FIG + "skill_scores_" + name + ".png",dpi=300)
	plt.close(fig)
	print("Saved",FIG + "skill_scores_" + name + ".png")

def table(name,rows,xs,xn,caption,series=None):
	f=lambda v:"" if pd.isna(v) else format(v,".2f").replace("-","$-$")
	body=[]
	for lab,T in rows:
		first=True
		for m,ml,_ in COLS:
			for r,rl in ([("","")] if m in FREE else [("_P1","50\\%"),("_P2","tuned k")]) if not series else [(d,dl) for _,d,dl in series]:
				d=(T[T.design==r] if series else T)
				d=d[d.metric==(m if m in FREE else m + ("_P2" if series else r))].drop_duplicates("x").set_index("x")
				cells=[lab.split("\n")[0].replace("≥","$\\geq$").replace("%","\\%") if first else "",ml + (", " + rl if rl else "")]
				for x in xs:
					v=d.value.get(x,np.nan)
					cells.append(f(v) + (" (" + f(d.clim.get(x)) + ")" if m!="anom_corr" and not pd.isna(v) else "") + ("$^*$" if m in TESTED and d.significant.get(x,False)==True else ""))
				body.append(" & ".join(cells) + " \\\\")
				first=False
		body.append("\\hline")
	tex=(r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{19cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{""" + "l"*(2+len(xs)) + r"""}
\hline
""" + " & ".join(["","Score"]+xn) + r""" \\
\hline
""" + "\n".join(body) + r"""
\end{tabular}
\end{minipage}
\end{document}
""")
	fn="tables/skill_scores_" + name
	open(fn + ".tex","w").write(tex)
	subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",fn + ".tex"],check=True,stdout=subprocess.DEVNULL)
	subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",fn + ".pdf",fn],check=True)
	for ext in ["aux","log"]:
		os.remove(fn + "." + ext)

REF=(" Values (climatology with the same rule; blank: never predicts an event, then tested against no skill); $^*$ significant at the one-sided 5\\% level (anomaly correlation: forecasts shuffled in time; ROC area and SEDI: better than the "
	"climatology, paired permutation swapping whole years).")
TEST={"pastonly":"past-only test (2016--2024; bias adjustment, %stuned k and climatology from earlier years only)","leaveout":"leave-out test (leave-5-years-out bias adjustment, leave-one-year-out %stuned k and climatology)"}
def load(var,design):
	if var=="dhw4":
		T=pd.read_csv(D + "skill_" + design + ".csv")
	else:
		t=var[9:]
		T=pd.read_csv(PO + "t" + t + "/skill_vs_clim.csv" if design=="pastonly" else LO + ("" if t=="10" else "t" + t + "/") + "skill_vs_clim.csv")
	return T[T.design==design].assign(x=lambda d:d.lead)
def counts(T,st,var,lab):
	d=T[(T.stratum==st)&(T.metric=="roc")&(T.lead==1)].iloc[0]
	if var=="dhw4":
		return lab
	return lab + "\nn = " + format(int(d.n),",") + "\n(" + format(int(d.n_events),",") + " ≥ " + var[9:] + "%)"

todo=sys.argv[1:]
want=lambda n:not todo or n in todo
for var in ["dhw4","bleaching10","bleaching30"]:
	for design in ["pastonly","leaveout"]:
		name=var + "_" + design
		if not want(name):
			continue
		T=load(var,design)
		rows=[(counts(T,s,var,l),T[T.stratum==s]) for s,l in STRATA]
		X=list(range(1,8)) if var=="dhw4" else list(range(0,8))
		figure(name,rows,X,"Forecast lead month",["Obs." if x==0 else str(x) for x in X])
		what="DHW $\\geq$ 4 $^\\circ$C-weeks at the coral reef cells of the five forecast provinces" if var=="dhw4" else ("heat-driven bleaching $\\geq$ " + var[9:] + "\\% at the validation surveys"
			+ (" (without the NW Pacific)" if var=="bleaching30" else ""))
		table(name,[(l,d) for (l,d) in rows],[x for x in (0,1,4,7) if x in X],["Observed DHW" if x==0 else "Lead " + str(x) for x in (0,1,4,7) if x in X],
			"Hindcast skill for " + what + ", " + TEST[design] % ("" if var=="dhw4" else "impact models, ") + "." + REF)
if want("dhw4_leaveout_initmonth"):
	T=load("dhw4","leaveout")
	T=T[T.stratum.str.startswith("tm")]
	#initialisation month m at lead L verifies in target month m + L - 1
	T=T.assign(x=(T.stratum.str[2:].astype(int)-1-(T.lead-1))%12+1)
	rows=[("Lead month " + str(l),T[T.lead==l]) for l in (1,4,7)]
	figure("dhw4_leaveout_initmonth",rows,range(1,13),"Initialisation month",list("JFMAMJJASOND"))
	table("dhw4_leaveout_initmonth",rows,[1,4,7,10],["January","April","July","October"],"Hindcast skill for DHW $\\geq$ 4 $^\\circ$C-weeks by initialisation month (selected months), "
		+ TEST["leaveout"] % "" + "; k tuned over all months." + REF)
if want("bleaching30_leaveout_fe_variants"):
	T=pd.read_csv(LO + "t30/fe_variants_skill.csv").assign(x=lambda d:d.lead)
	V={"a":"Heat-driven forecast\nvs total bleaching","b":"Heat-driven forecast\nvs heat-driven obs.","c":"Heat + fixed effects\nvs total bleaching"}
	ev=T[(T.metric=="roc")&(T.lead==1)].set_index("variant").n_events
	rows=[(V[v] + "\n(" + format(int(ev[v]),",") + " ≥ 30%)",T[T.variant==v]) for v in "abc"]
	figure("bleaching30_leaveout_fe_variants",rows,range(8),"Forecast lead month",["Obs."]+[str(x) for x in range(1,8)])
	table("bleaching30_leaveout_fe_variants",[(V[v].replace("\n"," "),T[T.variant==v]) for v in "abc"],[0,1,4,7],["Observed DHW","Lead 1","Lead 4","Lead 7"],"Hindcast skill for bleaching $\\geq$ 30\\% under three "
		"treatments of the impact models' fixed effects (leave-out test, without the NW Pacific): heat-driven forecast against total observed bleaching; against observed heat-driven bleaching (main "
		"approach); and heat-driven forecast plus the fixed-effect baseline of the leave-one-year-out fit against total observed bleaching." + REF)
if want("bleaching30_comparison_2016-2024"):
	T=pd.read_csv(PO + "t30/skill_vs_clim.csv").assign(x=lambda d:d.lead)
	SER=[("#d62828","pastonly","past-only"),("k","leaveout_2016-2024","leave-out")]
	rows=[(counts(T[T.design=="pastonly"],s,"bleaching30",l),T[T.stratum==s]) for s,l in STRATA]
	mk=lambda c:Line2D([],[],color=c,lw=1.1)
	figure("bleaching30_comparison_2016-2024",rows,range(8),"Forecast lead month",["Obs."]+[str(x) for x in range(1,8)],series=[s[:2] for s in SER],
		legend=([mk("#d62828"),mk("k"),Line2D([],[],color="0.3",ls="--",lw=0.6)],["Past-only, tuned k","Leave-out, tuned k","Climatology of each test"]))
	table("bleaching30_comparison_2016-2024",rows,[0,1,4,7],["Observed DHW","Lead 1","Lead 4","Lead 7"],"Hindcast skill for heat-driven bleaching $\\geq$ 30\\% (tuned k, without the NW Pacific) of the past-only and the "
		"leave-out test on the same years, 2016--2024." + REF,series=SER)
