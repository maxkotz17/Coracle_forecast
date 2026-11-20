import os
import sys
import subprocess
import numpy as np
import pandas as pd
from multiprocessing import Pool
from scipy.stats import rankdata
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from impact import Impact
from skillplots import leads,yesno_metrics

#Robustness of the bleaching hindcast validation to how the fixed effects (FE) of the impact models are treated (user
#2026-11-05; FE models in hindcast validation are novel). Three variants, all surveys of the v2 validation sample (47), pooled
#scores as the top row of 78's skill_scores_bleaching.png (ROC area | SEDI | H | F | false alarm ratio | frequency bias; rules
#50% agreement and k tuned per coral reef province and lead, leave-one-year-out, to frequency bias 1), each forecast (lead 0 =
#observed DHW, 1-7) against the flat LOYO climatology treated the same way:
# a "raw": heat-driven forecast f(DHW) - f(0) against TOTAL observed bleaching (>= 10%)
# b "adjusted" (main, 75): heat-driven forecast against observed heat-driven bleaching (observed minus the zero-DHW baseline
#   of the full fit of the province model, impact.heat_driven_obs; y of 47)
# c "full": full FE-model prediction = heat-driven forecast + zero-DHW baseline (site + ecoregion x month + mean year FE +
#   f(0)) against TOTAL observed bleaching. Baseline from the LEAVE-ONE-YEAR-OUT fit without the survey's year (80, "site":
#   own site effect where the site was fitted in other years, else the ecoregion mean, else the province mean; year effect of
#   the target year unknown -> mean), i.e. what a forecaster could have known; added to every realisation (forecast: the
#   1000 member x parameter draws of 47; climatology: the other years' observed DHW x draws of 75).
#Continuous score = mean prediction over realisations (ROC); p = fraction of realisations >= 10% (rules). Significance as 75:
#paired year-swap permutation (1000), forecast minus climatology above the one-sided 95th percentile (ROC; SEDI also > 0).
#Inputs: 47 survey_prob.parquet, 75 clim_loyo_survey.parquet (check), 80 baseline_adjusted_targets.csv (B_site), 26 v2 forecast
#DHW, 71 survey_dhw_allyears.npz. Outputs: model_outputs/<spec>/fe_variants_skill.csv,
#figs/hindcast_validation/<spec>/skill_scores_fe_variants.png, tables/fe_variants_skill_<spec>.{tex,pdf,jpg}
#Since 2026-11-20 (user): threshold argument (t30 = bleaching >= 30%, the only threshold now shown; rule P2 = k tuned at that threshold)
#and l5yo = leave-5-years-out bias-adjusted DHW (103 fit=l5yo; 47 / 75 l5yo outputs) with the leave-one-year-out impact models.
#Usage: python 87_fe_skill_variants.py [spec, default v2_mixed] [t30] [l5yo] -> model_outputs/<spec>/[l5yo/][t30/]fe_variants_skill.csv,
#figs/hindcast_validation/<spec>/[l5yo/][t30/]skill_scores_fe_variants.png, tables/fe_variants_skill_<spec>[_t30][_l5yo].{tex,pdf,jpg}

from impact import threshold_arg
from coracle_utils import product_arg
SPEC=next((a for a in sys.argv[1:] if not a.startswith("t") and a!="l5yo"),"v2_mixed")
THR,TSUB=threshold_arg(sys.argv[1:])
PROD,PSUB=product_arg(sys.argv[1:])
OUT="model_outputs/" + SPEC + "/" + PSUB + TSUB
FIG="figs/hindcast_validation/" + SPEC + "/" + PSUB + TSUB
N_REAL=1000
NPERM=1000
QQ=0.95
NCPU=8
nmem=25
L=[0]+list(leads)

P=pd.read_parquet(OUT + "survey_prob.parquet")
n=len(P)
D="data/bleach_validation/"
S=pd.read_csv(D + "surveys_v2.csv",low_memory=False).set_index("survey").loc[P.survey]
Bl=pd.read_csv("model_outputs/" + SPEC + "/baseline_adjusted_targets.csv").set_index("survey").B_site.reindex(P.survey).values
assert np.isfinite(Bl).all()
yr=P.Date_Year.values
reg=P.region.values
obs=P.obs.values

#### Realisations (as 47: rng(1), coracle_v1 draws first) ####
rng_b=np.random.default_rng(1)
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
rng_b.multivariate_normal(np.zeros(2),vcov,size=N_REAL)
IM=Impact(SPEC)
models=IM.model_of(S.coord_id.values)
eps_m=IM.draws(N_REAL,rng_b)
member_idx=np.arange(N_REAL)%nmem
F=pd.read_parquet(D + PSUB + "survey_forecast_dhw_v2.parquet")
Fm=F.pivot_table(index="survey",columns=["lead_month","member"],values="dhw").loc[P.survey]
pF={v:{} for v in "abc"}
sF={v:{} for v in "abc"}
for l in L:
	dhw=Fm[l].values[:,member_idx] if l>0 else np.broadcast_to(S.obs_cell.values[:,None],(n,N_REAL))
	B=IM.bleach(dhw,models,years=yr,eps=eps_m)
	p,s=(B>=THR).mean(1),B.mean(1)
	assert np.allclose(p,P["p_" + str(l)].values) and np.allclose(s,P["s_" + str(l)].values),"realisations differ from 47"
	pF["a"][l],sF["a"][l]=p,s
	pF["b"][l],sF["b"][l]=p,s
	pF["c"][l],sF["c"][l]=((B+Bl[:,None])>=THR).mean(1),s+Bl
	print("forecast lead",l,flush=True)

#### LOYO climatology (as 75), heat-driven and + baseline ####
Z=np.load(D + "survey_dhw_allyears.npz")
pidx={(int(c),int(m)):i for i,(c,m) in enumerate(Z["pairs"])}
pi=np.array([pidx[(int(c),int(m))] for c,m in zip(S.coord_id,S.Date_Month)])
exc,excB,tot,cnt=np.zeros(n),np.zeros(n),np.zeros(n),np.zeros(n)
for j,Y in enumerate(Z["years"]):
	dhw=Z["obs"][pi,j]
	ok=np.isfinite(dhw)&(yr!=Y)
	B=IM.bleach(np.broadcast_to(dhw[ok][:,None],(ok.sum(),N_REAL)),models[ok],years=yr[ok],eps=eps_m)
	fin=np.isfinite(B)
	exc[ok]+=(B>=THR).sum(1)
	excB[ok]+=((B+Bl[ok,None])>=THR).sum(1)
	tot[ok]+=np.where(fin,B,0).sum(1)
	cnt[ok]+=fin.sum(1)
C=pd.read_parquet(OUT + "clim_loyo_survey.parquet").set_index("survey").loc[P.survey]
assert np.allclose(exc/cnt,C.p_clim.values) and np.allclose(tot/cnt,C.s_clim.values),"climatology differs from 75"
pC={"a":exc/cnt,"b":exc/cnt,"c":excB/cnt}
sC={"a":tot/cnt,"b":tot/cnt,"c":tot/cnt+Bl}
Y={"a":obs>=THR,"b":P.y.values.astype(bool),"c":obs>=THR}
print("Event rates:",{v:round(float(Y[v].mean()),3) for v in Y},flush=True)

#### Rules: 50% and k tuned per province and lead, leave-one-year-out (as 41 / 75) ####
kgrid=np.round(np.arange(0.01,1.0001,0.01),2)
def tune_k(p,yy):
	k=np.full(n,0.5)
	for g in np.unique(reg):
		gi=reg==g
		for Yr in np.unique(yr[gi]):
			tr=gi&(yr!=Yr)
			if yy[tr].sum()>0:
				fb=np.array([(p[tr]>=kk).sum() for kk in kgrid])/yy[tr].sum()
				k[gi&(yr==Yr)]=kgrid[np.argmin(np.abs(fb-1))]
	return k

uyears,year_idx=np.unique(yr,return_inverse=True)
flips=np.random.default_rng(13).random((NPERM,len(uyears)))<0.5
EXTRA=["hit_rate","false_alarm_rate","false_alarm_ratio","freq_bias"]
def auc(score,yy):
	r=rankdata(score)
	npos=yy.sum()
	return (r[yy].sum()-npos*(npos+1)/2)/(npos*(len(yy)-npos))
def yesno(yes,yy):
	return {k:float(v) for k,v in yesno_metrics((yes&yy).sum(),(~yes&yy).sum(),(yes&~yy).sum(),(~yes&~yy).sum()).items()}
def scores(s,y1,y2,yy):
	r1,r2=yesno(y1,yy),yesno(y2,yy)
	return dict(roc=auc(s,yy),sedi_P1=r1["sedi"],sedi_P2=r2["sedi"],**{k + "_P1":r1[k] for k in EXTRA},**{k + "_P2":r2[k] for k in EXTRA})

def run(args):
	v,l=args
	yy=Y[v]
	Fv=(sF[v][l],pF[v][l]>=0.5,pF[v][l]>=tune_k(pF[v][l],yy))
	Cv=(sC[v],pC[v]>=0.5,pC[v]>=tune_k(pC[v],yy))
	vf,vc=scores(*Fv,yy),scores(*Cv,yy)
	null={k:[] for k in ["roc","sedi_P1","sedi_P2"]}
	for b in range(NPERM):
		sw=flips[b][year_idx]
		a=scores(*(np.where(sw,c,f) for f,c in zip(Fv,Cv)),yy)
		c=scores(*(np.where(sw,f,c) for f,c in zip(Fv,Cv)),yy)
		for k in null:
			null[k].append(a[k]-c[k])
	rows=[]
	for k in vf:
		row=dict(variant=v,lead=l,metric=k,value=vf[k],clim=vc[k])
		if k in null:
			nd=np.array(null[k])
			q=np.nanquantile(nd,QQ)
			row.update(diff=vf[k]-vc[k],null_q=q,p_value=(np.sum(nd>=vf[k]-vc[k])+1)/(np.isfinite(nd).sum()+1),significant=bool(vf[k]-vc[k]>q))
		rows.append(row)
	print("variant",v,"lead",l,"done",flush=True)
	return rows

VAR={"a":"Heat-driven forecast\nvs total bleaching","b":"Heat-driven forecast\nvs heat-driven obs.","c":"Full model (heat + FE)\nvs total bleaching"}
if __name__=="__main__":
	with Pool(NCPU) as pool:
		R=pd.DataFrame(sum(pool.map(run,[(v,l) for v in "abc" for l in L]),[]))
	R.to_csv(OUT + "fe_variants_skill.csv",index=False)
	pd.set_option("display.width",250)
	print(R[R.metric.isin(["roc","sedi_P1","sedi_P2"])&R.lead.isin([0,1,4,7])].pivot_table(index=["metric","variant"],columns="lead",
		values=["value","clim","significant"]).round(3).to_string())
	#Check: variant b = 75's top row
	Q=pd.read_csv(OUT + "skill_vs_clim.csv").query("stratum=='All'").set_index(["metric","lead"]).value
	b=R[R.variant=="b"].set_index(["metric","lead"]).value
	common=b.index.intersection(Q.index)
	print("Max |b - 75|:",float(np.nanmax(np.abs(b[common]-Q[common]))))

	#### Figure: one row per variant, columns as 78 ####
	cols=[("roc","ROC area"),("sedi","SEDI"),("hit_rate","Hit rate H"),("false_alarm_rate","False alarm rate F"),
		("false_alarm_ratio","False alarm ratio"),("freq_bias","Frequency bias")]
	rules={"P1":"50% agreement","P2":"Tuned k"}
	rcol={"P1":"#2a78d6","P2":"#eb6834","roc":"0.25"}
	ylims={"roc":(0.5,1),"sedi":(-0.2,1),"hit_rate":(0,1),"false_alarm_rate":(0,1),"false_alarm_ratio":(0,1),"freq_bias":(0,2)}
	X=np.array(L)
	fig,axs=plt.subplots(3,len(cols),figsize=(WIDTH,1.6*3+0.3),sharex=True)
	for i,v in enumerate("abc"):
		T=R[R.variant==v]
		for j,(m,ml) in enumerate(cols):
			ax=axs[i,j]
			for k,r in enumerate(["roc"] if m=="roc" else list(rules)):
				d=T[T.metric==(m if m=="roc" else m + "_" + r)].set_index("lead").reindex(X)
				c=rcol[r]
				dx=0 if m=="roc" else (k-0.5)*0.12
				if m in ["roc","sedi"]:
					sig=d.significant.astype("boolean").fillna(False).values.astype(bool)&((d.value>0).values if m=="sedi" else True)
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
			if i==2:
				ax.set_xlabel("Forecast lead month",fontsize=6.5)
			if j==0:
				ax.set_ylabel(VAR[v] + "\n(" + format(int(Y[v].sum()),",") + " ≥ " + str(THR) + "%)",fontsize=6)
		axs[i,0].text(-0.62,1.04,"abc"[i],transform=axs[i,0].transAxes,fontweight="bold",fontsize=LETTER,ha="right")
	h=[Line2D([],[],color=rcol[r],marker="o",ms=3,lw=0.9) for r in ["roc","P1","P2"]]+[Line2D([],[],color="0.3",ls="--",lw=0.6)]
	fig.legend(h,["Predicted bleaching (both rules)"]+list(rules.values())+["Climatology"],loc="upper center",ncol=4,frameon=False,fontsize=6.5)
	fig.tight_layout(rect=(0,0,1,0.94),h_pad=0.5,w_pad=0.3)
	os.makedirs(FIG,exist_ok=True)
	fn=FIG + "skill_scores_fe_variants.png"
	fig.savefig(fn,dpi=300)
	print("Saved",fn)

	#### Table: ROC and SEDI, leads 0, 1, 4, 7 ####
	f=lambda x:"" if pd.isna(x) else format(x,".2f").replace("-","$-$")
	lab={"a":"(a) Heat-driven vs total","b":"(b) Heat-driven vs heat-driven obs.","c":"(c) Heat + FE vs total"}
	body=[]
	for v in "abc":
		for m,ml in [("roc","ROC area"),("sedi_P1","SEDI, 50\\%"),("sedi_P2","SEDI, tuned k")]:
			d=R[(R.variant==v)&(R.metric==m)].set_index("lead")
			cells=[lab[v] if m=="roc" else "",ml]+[f(d.value[l]) + " (" + f(d.clim[l]) + ")" + ("$^*$" if d.significant[l] and d.value[l]>0 else "") for l in [0,1,4,7]]
			body.append(" & ".join(cells) + " \\\\")
		body.append("\\hline")
	caption=("Bleaching hindcast skill (all " + format(n,",") + " validation surveys, threshold " + str(THR) + "\\%" + ("; leave-5-years-out bias-adjusted DHW" if PSUB else "") + ") under three "
		"treatments of the impact models' fixed effects (FE): (a) heat-driven forecast f(DHW) $-$ f(0) against total observed "
		"bleaching; (b, main) heat-driven forecast against observed heat-driven bleaching (observed minus the zero-DHW baseline of "
		"the province model's full fit); (c) full model prediction (heat-driven forecast + zero-DHW baseline of the "
		"leave-one-year-out fit: site, ecoregion $\\times$ month and mean year FE, f(0)) against total observed bleaching. Values "
		"(flat leave-one-year-out climatology treated the same way); $^*$ significantly better than the climatology (paired "
		"year-swap permutation, one-sided 5\\%). Lead 0: observed DHW.")
	tex=(r"""\documentclass[border=12pt]{standalone}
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
Variant & Metric & Lead 0 (observed) & Lead 1 & Lead 4 & Lead 7 \\
\hline
""" + "\n".join(body) + r"""
\end{tabular}
\end{minipage}
\end{document}
""")
	name="tables/fe_variants_skill_" + SPEC + ("_t" + str(THR) if TSUB else "") + ("_l5yo" if PSUB else "")
	open(name + ".tex","w").write(tex)
	subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
	subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
	for ext in ["aux","log"]:
		os.remove(name + "." + ext)
	print("Saved " + name + ".{tex,pdf,jpg}")
