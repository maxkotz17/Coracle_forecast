import os
import sys
from coracle_utils import product_arg
import subprocess
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from impact import threshold_arg
apply_figstyle()

#SI figures (user 2026-11-01): full set of skill scores of the two yes/no forecast rules against the flat
#leave-one-year-out climatology, one figure each for DHW >= 4 (76) and bleaching (75):
# rule 1 "50% agreement": >= 50% of members (DHW) / realisations (bleaching) reach the threshold
# rule 2 "tuned k": >= k of members / realisations, k tuned per region and lead to frequency bias 1 on the other years
#Columns ROC area (of the forecast probability for DHW / predicted bleaching for bleaching: shared by both rules) | SEDI |
#hit rate H | false alarm rate F | false alarm ratio | frequency bias; rows all / El Nino / non-El Nino (target months for
#DHW, surveys for bleaching); bleaching lead 0 = observed DHW. Dashed: the climatology (same rule, its own k).
#Filled markers (ROC, SEDI): significantly better than the climatology (paired year-swap permutation, one-sided 95th
#percentile; SEDI also > 0); H, F, FAR and bias have no test (always filled). The climatology of the 50% rule is almost
#never >= 0.5 (H, F, bias ~0, SEDI undefined or low): its tuned-k counterpart is the meaningful reference.
#Usage: python 78_plot_skill_scores_SI.py [spec, default v2_mixed] [t<N>] -> figs/hindcast_validation/<spec>/[t<N>/]
#skill_scores_{dhw,bleaching}.png, tables/skill_scores_{dhw,bleaching}_<spec>[_t<N>].{tex,pdf,jpg} (all strata, leads
#0 or 1, 4, 7)

SPEC=next((a for a in sys.argv[1:] if not a.startswith("t") and a not in ("l5yo","pastonly")),"v2_mixed")
THR,TSUB=threshold_arg(sys.argv[1:])
#DHW product (user 2026-11-20): argument l5yo -> leave-5-years-out bias-adjusted hindcast DHW (103 fit=l5yo,
#data/bleach_validation/l5yo/), outputs in model_outputs/<spec>/l5yo/[t<N>/] and data/skill/l5yo/ -> figs/hindcast_validation/<spec>/l5yo/[t<N>/], tables *_l5yo; impact models, k and climatology leave-one-year-out as before
PROD,PSUB=product_arg(sys.argv[1:])
OUT="model_outputs/" + SPEC + "/" + PSUB + TSUB
FIG="figs/hindcast_validation/" + SPEC + "/" + PSUB + TSUB
#Past-only (user 2026-11-20): argument pastonly -> the same figures for the rolling past-only validation (104 design rolling_strata, DHW;
#106's per-survey predictions, bleaching >= 30%): every test year 2016-2024 forecast with fit_2002-(Y-1), impact models, k and
#climatology from years < Y; rules 50% and tuned k (DHW) / nested k (bleaching); climatology = the past-only climatology of the same
#rule (bleaching 50% rule: not stored, omitted); no significance tests (markers all filled) -> figs/hindcast_validation/<spec>/past_only/,
#tables skill_scores_{dhw,bleaching}_<spec>_pastonly
PASTONLY="pastonly" in sys.argv[1:]
PO_PERIOD=(2016,2024)
if PASTONLY:
	FIG="figs/hindcast_validation/" + SPEC + "/past_only/"
os.makedirs(FIG,exist_ok=True)
os.makedirs("tables",exist_ok=True)
cols=[("roc","ROC area"),("sedi","SEDI"),("hit_rate","Hit rate H"),("false_alarm_rate","False alarm rate F"),
	("false_alarm_ratio","False alarm ratio"),("freq_bias","Frequency bias")]
rules={"P1":"50% agreement","P2":"Tuned k"}
rcol={"P1":"#2a78d6","P2":"#eb6834","P3":"#7b3294","roc":"0.25"}
#Thresholds above 10% (user 2026-11-05): third rule, nested k (k tuned at this threshold AND exposed at 10%; 75 P3)
if TSUB:
	rules={"P1":"50% agreement","P2":"Tuned k (10%)","P3":"Nested k"}
strata=[("All","All"),("El Nino","El Niño"),("non-El Nino","Non-El Niño")]
ylims={"roc":(0.5,1),"sedi":(-0.2,1),"hit_rate":(0,1),"false_alarm_rate":(0,1),"false_alarm_ratio":(0,1),"freq_bias":(0,2)}

def key(var,m,r):
	"""Column name of metric m of rule r in the 75 / 76 outputs."""
	if m=="roc":
		return "roc"
	if m=="sedi":
		return {"dhw":{"P1":"sedi","P2":"sedi_k"},"bleaching":{"P1":"sedi_P1","P2":"sedi_P2","P3":"sedi_P3"}}[var][r]
	return m + "_" + r

def figure(var,T,X,rowlab,thr_lab):
	fig,axs=plt.subplots(len(strata),len(cols),figsize=(WIDTH,1.6*len(strata)+0.3),sharex=True)
	for i,(st,stl) in enumerate(strata):
		for j,(m,ml) in enumerate(cols):
			ax=axs[i,j]
			for k,r in enumerate(["roc"] if m=="roc" else list(rules)):
				d=T[(T.stratum==st)&(T.metric==key(var,m,r))].set_index("lead").reindex(X)
				c=rcol[r]
				dx=0 if m=="roc" else (k-(len(rules)-1)/2)*0.12
				if m in ["roc","sedi"] and not PASTONLY:
					sig=d.significant.fillna(False).values.astype(bool)&((d.value>0).values if m=="sedi" else True)
				else:
					sig=np.ones(len(X),bool)
				ax.plot(X+dx,d.value,"-",color=c,lw=0.9)
				ax.scatter(X+dx,d.value,s=6,color=c,zorder=3,facecolors=np.where(sig,c,"white"),linewidths=0.7)
				ax.axhline(d.clim.get(1,np.nan),color=c,ls="--",lw=0.6,zorder=0)
			ax.axhline({"sedi":0,"freq_bias":1}.get(m,np.nan),color="0.6",lw=0.5)
			ax.set_ylim(*ylims[m])
			ax.set_xticks(X)
			ax.set_xticklabels(["Obs." if x==0 else str(x) for x in X],fontsize=5.5)
			ax.tick_params(labelsize=6)
			ax.spines[["top","right"]].set_visible(False)
			ax.grid(axis="y",color="0.92",lw=0.5)
			if i==0:
				ax.set_title(ml,fontsize=6.5,pad=4)
			if i==len(strata)-1:
				ax.set_xlabel("Forecast lead month",fontsize=6.5)
			if j==0:
				ax.set_ylabel(rowlab[st],fontsize=6)
		axs[i,0].text(-0.5,1.04,"abc"[i],transform=axs[i,0].transAxes,fontweight="bold",fontsize=LETTER,ha="right")
	h=[Line2D([],[],color=rcol["roc"],marker="o",ms=3,lw=0.9)]+[Line2D([],[],color=rcol[r],marker="o",ms=3,lw=0.9) for r in rules]+[Line2D([],[],color="0.3",ls="--",lw=0.6)]
	fig.legend(h,["Forecast probability (" + ("all" if len(rules)>2 else "both") + " rules)" if var=="dhw" else "Predicted bleaching (" + ("all" if len(rules)>2 else "both") + " rules)"]+list(rules.values())+["Climatology"],
		loc="upper center",ncol=len(rules)+2,frameon=False,fontsize=6.5)
	fig.tight_layout(rect=(0,0,1,0.94),h_pad=0.5,w_pad=0.3)
	fn=FIG + "skill_scores_" + var + ".png"
	fig.savefig(fn,dpi=300)
	print("Saved",fn)
	table(var,T,[X[0],1,4,7] if X[0]==0 else [1,4,7],thr_lab)

def table(var,T,leads_t,thr_lab):
	f=lambda v:"" if pd.isna(v) else format(v,".2f").replace("-","$-$")
	body=[]
	for st,stl in strata:
		for r in ["roc"]+list(rules):
			for m,ml in cols:
				if (r=="roc")!=(m=="roc"):
					continue
				d=T[(T.stratum==st)&(T.metric==key(var,m,r))].set_index("lead")
				lab=(stl + ", " + ("probability" if r=="roc" else rules[r].replace("%","\\%"))) if m in ["roc","sedi"] else ""
				cells=[lab,ml]+[f(d.value.get(l)) + " (" + f(d.clim.get(l)) + ")" + ("$^*$" if m in ["roc","sedi"] and bool(d.significant.get(l,False)) else "") for l in leads_t]
				body.append(" & ".join(cells) + " \\\\")
		body.append("\\hline")
	src=" with the leave-5-years-out bias adjustment" if PSUB else ""
	what=("forecast DHW $\\geq$ 4 at all reef cells (target months to April 2026)" + src if var=="dhw" else
		"bleaching $\\geq$ " + str(THR) + "\\% at the validation surveys (leave-one-year-out impact models " + SPEC.replace("_","\\_") + ")" + src)
	if PASTONLY:
		what=("forecast DHW $\\geq$ 4 at all reef cells" if var=="dhw" else "heat-driven bleaching $\\geq$ 30\\% at the validation surveys")
		caption=("Rolling past-only hindcast skill (test years " + str(PO_PERIOD[0]) + "--" + str(PO_PERIOD[1]) + ") for " + what + ": every test year "
			"forecast with the expanding-window bias adjustment fitted up to the year before" + ("" if var=="dhw" else ", impact models fitted on the earlier surveys") +
			", 50\\% rule and k tuned on the earlier years" + (" (nested k)" if var=="bleaching" else "") + ". Values (climatology: past-only "
			"climatology, same rule; not available for the bleaching 50\\% rule). No significance test." + (" Lead 0: observed DHW." if var=="bleaching" else ""))
	else:
		caption=("Hindcast skill of the two yes/no rules for " + what + ": 50\\% agreement and k tuned per coral reef province and lead to frequency "
		"bias 1 (leave-one-year-out). Values (climatology: flat leave-one-year-out climatology, same rule); $^*$ significantly better "
		"than the climatology (paired year-swap permutation, one-sided 5\\%)." + (" Lead 0: observed DHW." if var=="bleaching" else ""))
	hdr=" & ".join(["Rule","Metric"]+["Lead 0 (observed)" if l==0 else "Lead " + str(l) for l in leads_t])
	tex=(r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{19cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{""" + "l"*(2+len(leads_t)) + r"""}
\hline
""" + hdr + r""" \\
\hline
""" + "\n".join(body) + r"""
\end{tabular}
\end{minipage}
\end{document}
""")
	name="tables/skill_scores_" + var + "_" + SPEC + ("_pastonly" if PASTONLY else ("_t" + str(THR) if TSUB else "") + ("_l5yo" if PSUB else ""))
	open(name + ".tex","w").write(tex)
	subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
	subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
	for ext in ["aux","log"]:
		os.remove(name + "." + ext)
	print("Saved " + name + ".{tex,pdf,jpg}")

if PASTONLY:
	from skillplots import yesno_metrics
	from scipy.stats import rankdata
	def auc(score,yy):
		r=rankdata(score)
		npos=yy.sum()
		return np.nan if npos in (0,len(yy)) else (r[yy].sum()-npos*(npos+1)/2)/(npos*(len(yy)-npos))
	MET=["hit_rate","false_alarm_rate","false_alarm_ratio","freq_bias"]
	#DHW (104 rolling_strata, Global = pooled forecast provinces)
	R=pd.read_csv("data/skill/expanding/dhw_past_only.csv",dtype={"start_year":str},low_memory=False)
	R=R[(R.design=="rolling_strata")&(R.group=="Global")&(R.period==str(PO_PERIOD[0]) + "-" + str(PO_PERIOD[1]))]
	assert len(R),"run 104 with the rolling strata first"
	rows=[]
	for (st,l),g in R.groupby(["stratum","lead"]):
		g=g.set_index("system")
		for metric,f_,c_,col in [("roc","Past-only","Past-only clim","roc"),("sedi","Past-only (50%)","Past-only clim (50%)","sedi"),
				("sedi_k","Past-only","Past-only clim","sedi")]+[(m + "_P1","Past-only (50%)","Past-only clim (50%)",m) for m in MET]+[(m + "_P2","Past-only","Past-only clim",m) for m in MET]:
			rows.append(dict(stratum=st,lead=l,metric=metric,value=g.loc[f_,col],clim=g.loc[c_,col],significant=True))
	rules={"P1":"50% rule","P2":"Tuned k"}
	figure("dhw",pd.DataFrame(rows),np.arange(1,8),dict(strata),"4")
	#Bleaching >= 30% (106 rolling per-survey predictions; El Nino surveys as 47)
	B=pd.read_parquet("model_outputs/past_only/bleaching_rolling_surveys.parquet")
	B=B[B.year.between(*PO_PERIOD)]
	el=pd.read_parquet("model_outputs/" + SPEC + "/t30/survey_prob.parquet").set_index("survey").elnino.reindex(B.survey)
	assert el.notna().all()
	el=el.values.astype(bool)
	yy=B.obs_heat_driven.values>=30
	mk={"All":np.ones(len(B),bool),"El Nino":el,"non-El Nino":~el}
	rows=[]
	for st,sel in mk.items():
		y_=yy[sel]
		def sc(yes):
			h,m_,fa,cn=(yes&y_).sum(),(~yes&y_).sum(),(yes&~y_).sum(),(~yes&~y_).sum()
			return {k:float(v) for k,v in yesno_metrics(h,m_,fa,cn).items()}
		cy=sc(B.yes_clim.values[sel])
		for l in range(8):
			s1,s3=sc(B["p30_" + str(l)].values[sel]>=0.5),sc(B["yes_" + str(l)].values[sel])
			rows.append(dict(stratum=st,lead=l,metric="roc",value=auc(B["s_" + str(l)].values[sel],y_),clim=auc(B.s_clim.values[sel],y_),significant=True))
			for r,s_,c_ in [("P1",s1,None),("P3",s3,cy)]:
				for m in ["sedi"]+MET:
					rows.append(dict(stratum=st,lead=l,metric=m + "_" + r,value=s_[m],clim=np.nan if c_ is None else c_[m],significant=True))
	rules={"P1":"50% rule","P3":"Nested k"}
	THR=30
	rowlab={s_:l_ + "\nn = " + format(int(mk[s_].sum()),",") + " (" + format(int(yy[mk[s_]].sum()),",") + " ≥ 30%)" for s_,l_ in strata}
	figure("bleaching",pd.DataFrame(rows),np.arange(0,8),rowlab,"30")
	sys.exit()

#Bleaching: row labels with the number of surveys (and with bleaching >= threshold)
B=pd.read_csv(OUT + "skill_vs_clim.csv")
PS=pd.read_parquet(OUT + "survey_prob.parquet")
mk={"All":np.ones(len(PS),bool),"El Nino":PS.elnino.values,"non-El Nino":~PS.elnino.values}
rowlab={s:l + "\nn = " + format(int(mk[s].sum()),",") + " (" + format(int(PS.y.values[mk[s]].sum()),",") + " ≥ " + str(THR) + "%)" for s,l in strata}
figure("bleaching",B,np.arange(0,8),rowlab,str(THR))
if not TSUB:
	D=pd.read_csv("data/skill/" + PSUB + "dhw_vs_clim.csv")
	figure("dhw",D,np.arange(1,8),dict(strata),"4")
