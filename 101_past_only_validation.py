import os
import numpy as np
import pandas as pd
from scipy.stats import rankdata
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from impact import Impact,drop_excluded,heat_driven_obs
from skillplots import leads,yesno_metrics,rlab
apply_figstyle()

#EXPLORATORY (user 2026-11-14): "no future data" bleaching validation. Impact models fitted only on surveys before the event
#(101_past_only_fits.R: linear province models, cutoff 2015 / 2023), yes/no k tuned only on the surveys before the cutoff, and a
#past-only climatology (observed DHW at the survey location and calendar month in the years before the cutoff, other than the
#survey's own year, through the same past-only model), scored on the event surveys:
#  2015/16: surveys in 2015-2016, all five forecast provinces; 2023/24: surveys in 2023-2024, Tropical Atlantic only.
#Compared on the same surveys with the leave-one-year-out (LOYO) models: v2_linear (same form, all other years) and v2_mixed (main;
#47's realisations and 41's LOYO k), each with the LOYO climatology of 75 (k tuned as 75).
#Realisations as 47 (25 hindcast members x 1000 impact-parameter draws, rng(1)); target = observed heat-driven bleaching of the main
#validation (impact.heat_driven_obs with v2_mixed's full-fit baseline; the target definition, not used by any forecast).
#Rules: 50% agreement (P1) and tuned k (10%: k; 30%: nested k = k tuned at 30% AND yes at 10%, as the forecast product).
#No significance tests: one event per experiment (memory: markers only where calibratable).
#Outputs: model_outputs/past_only/scores.csv, figs/hindcast_validation/v2_mixed/past_only_skill.png,
#tables/past_only_skill.{tex,pdf,jpg}

OUT="model_outputs/past_only/"
os.makedirs(OUT,exist_ok=True)
N_REAL=1000
nmem=25
L=[0]+list(leads)
THRS=[10,30]
PROV=["Caribbean","GBR","NW_Pacific","Coral_Triangle","Western_Indian_Ocean"]
EXPS=[("2015/16",2015,[2015,2016],PROV),("2023/24",2023,[2023,2024],["Caribbean"]),
	#2023 and 2024 scored separately (user 2026-11-14; same pre-2023 fit and k): pooled, the long-lead scores mix in the between-season
	#ranking (forecasts for the 2023 surveys fall to the level of the far milder 2024 at leads >= 4)
	("2023",2023,[2023],["Caribbean"]),("2024",2023,[2024],["Caribbean"])]
#Figure and table: 2015/16 only (user 2026-11-14: all provinces, most data; the 2023 / 2024 Caribbean surveys are saturated and 2024 likely
#holds post-mortality surveys after the 2023 event that the half-of-6-month post-peak rule cannot catch (peaks ~8+ months apart));
#2023/24, 2023 and 2024 stay in scores.csv
FIGEXPS=["2015/16"]
kgrid=np.round(np.arange(0.01,1.0001,0.01),2)

#### Surveys (as 47) ####
D="data/bleach_validation/"
S=drop_excluded(pd.read_csv(D + "surveys_v2.csv",low_memory=False).merge(pd.read_csv(D + "survey_clim_dhw_v2.csv"),on="survey"))
F=pd.read_parquet(D + "survey_forecast_dhw_v2.parquet")
Fm=F.pivot_table(index="survey",columns=["lead_month","member"],values="dhw")
S=S[S.survey.isin(Fm.dropna().index)&S.obs_cell.notna()&S.clim_dhw.notna()].reset_index(drop=True)
S["region"]=S.coord_id.map(pd.read_csv("data/location_regions.csv").set_index("coord_id").region)
S=S[S.region.isin(PROV)].reset_index(drop=True)
Fm=Fm.loc[S.survey]
DHW={l:Fm[l].values for l in leads}
DHW[0]=S.obs_cell.values[:,None]
n=len(S)
yr=S.Date_Year.values
reg=S.region.values
obs_adj=heat_driven_obs(S,"v2_mixed")
Y={t:obs_adj>=t for t in THRS}
member_idx=np.arange(N_REAL)%nmem
print(n,"surveys in the forecast provinces",flush=True)

def draws(IM):
	rng=np.random.default_rng(1)
	coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
	vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
	rng.multivariate_normal(np.zeros(2),vcov,size=N_REAL)
	return IM.draws(N_REAL,rng)
def realise(IM,m,loyo):
	"""Fraction of realisations >= 10 / 30% and mean predicted bleaching per lead for surveys m."""
	eps=draws(IM)
	models=IM.model_of(S.coord_id.values[m])
	p={t:{} for t in THRS}
	s={}
	for l in L:
		dhw=DHW[l][m][:,member_idx] if l>0 else np.broadcast_to(DHW[0][m],(m.sum(),N_REAL))
		B=IM.bleach(dhw,models,years=yr[m] if loyo else None,eps=eps)
		for t in THRS:
			p[t][l]=(B>=t).mean(1)
		s[l]=B.mean(1)
	return p,s
def clim(IM,m,years_ok):
	"""Climatology for surveys m: observed DHW of the years allowed by years_ok(survey year, Y) through IM's realisations."""
	eps=draws(IM)
	Z=np.load(D + "survey_dhw_allyears.npz")
	pidx={(int(c),int(mm)):i for i,(c,mm) in enumerate(Z["pairs"])}
	pi=np.array([pidx[(int(c),int(mm))] for c,mm in zip(S.coord_id.values[m],S.Date_Month.values[m])])
	models=IM.model_of(S.coord_id.values[m])
	ym=yr[m]
	exc={t:np.zeros(m.sum()) for t in THRS}
	tot,cnt=np.zeros(m.sum()),np.zeros(m.sum())
	for j,Yr in enumerate(Z["years"]):
		dhw=Z["obs"][pi,j]
		ok=np.isfinite(dhw)&years_ok(ym,Yr)
		if not ok.any():
			continue
		B=IM.bleach(np.broadcast_to(dhw[ok][:,None],(ok.sum(),N_REAL)),models[ok],eps=eps)
		for t in THRS:
			exc[t][ok]+=(B>=t).sum(1)
		tot[ok]+=np.nansum(B,1)
		cnt[ok]+=np.isfinite(B).sum(1)
	return {t:exc[t]/cnt for t in THRS},tot/cnt
def k_train(p,yy,g,train):
	"""k per region tuned to frequency bias 1 on the training surveys (0.5 where they hold no event)."""
	k=np.full(len(p),0.5)
	for r in np.unique(g):
		tr=train&(g==r)
		if yy[tr].sum()>0:
			fb=np.array([(p[tr]>=kk).sum() for kk in kgrid])/yy[tr].sum()
			k[g==r]=kgrid[np.argmin(np.abs(fb-1))]
	return k
def k_loyo(p,yy):
	"""k per region and held-out year tuned on the other years (75's tune_k), all surveys."""
	k=np.full(n,0.5)
	for r in np.unique(reg):
		gi=reg==r
		for Yr in np.unique(yr[gi]):
			tr=gi&(yr!=Yr)
			if yy[tr].sum()>0:
				fb=np.array([(p[tr]>=kk).sum() for kk in kgrid])/yy[tr].sum()
				k[gi&(yr==Yr)]=kgrid[np.argmin(np.abs(fb-1))]
	return k
def auc(score,yy):
	r=rankdata(score)
	npos=yy.sum()
	if npos==0 or npos==len(yy):
		return np.nan
	return (r[yy].sum()-npos*(npos+1)/2)/(npos*(len(yy)-npos))

#Per-survey yes/no and scores of every variant: V[(variant)][t] = dict(yesP1={l}, yesK={l}, s={l}); climatology: lead "clim"
V={}
#LOYO v2_mixed (main): 47 / 41 outputs
for t in THRS:
	sub="" if t==10 else "t" + str(t) + "/"
	P=pd.read_parquet("model_outputs/v2_mixed/" + sub + "survey_prob.parquet").set_index("survey").reindex(S.survey)
	assert (P.y.values.astype(bool)==Y[t]).all()
	K=pd.read_csv("model_outputs/v2_mixed/" + sub + "bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
	V.setdefault("LOYO mixed (main)",{})[t]=dict(p={l:P["p_" + str(l)].values for l in L},s={l:P["s_" + str(l)].values for l in L},
		k={l:K.reindex(list(zip(reg,np.full(n,l),yr))).values for l in L})
	C=pd.read_parquet("model_outputs/v2_mixed/" + sub + "clim_loyo_survey.parquet").set_index("survey").reindex(S.survey)
	V.setdefault("LOYO mixed clim",{})[t]=dict(p={"clim":C.p_clim.values},s={"clim":C.s_clim.values},k={"clim":k_loyo(C.p_clim.values,Y[t])})
#LOYO v2_linear
IM=Impact("v2_linear")
allm=np.ones(n,bool)
p,s=realise(IM,allm,True)
for t in THRS:
	V.setdefault("LOYO linear",{})[t]=dict(p=p[t],s=s,k={l:k_loyo(p[t][l],Y[t]) for l in L})
pc,sc=clim(IM,allm,lambda ym,Yr:ym!=Yr)
for t in THRS:
	V.setdefault("LOYO linear clim",{})[t]=dict(p={"clim":pc[t]},s={"clim":sc},k={"clim":k_loyo(pc[t],Y[t])})
print("LOYO variants done",flush=True)

rows=[]
def score_rows(exp,t,variant,d,m,nest10=None):
	for l in d["p"]:
		yy=Y[t][m]
		yP1=d["p"][l][m]>=0.5
		yK=d["p"][l][m]>=d["k"][l][m]
		if nest10 is not None:
			yK&=nest10[l][m]
		for rule,yes in [("P1",yP1),("k",yK)]:
			for strat,sm in [("All",np.ones(m.sum(),bool))]+[(r,reg[m]==r) for r in np.unique(reg[m])]:
				e=yy[sm]
				mt=yesno_metrics((yes[sm]&e).sum(),(~yes[sm]&e).sum(),(yes[sm]&~e).sum(),(~yes[sm]&~e).sum())
				rows.append(dict(experiment=exp,threshold=t,variant=variant,rule=rule,stratum=strat,lead=l,n=int(sm.sum()),n_events=int(e.sum()),
					roc=auc(d["s"][l][m][sm],e),**{k:float(v) for k,v in mt.items()}))
def nested(d10):
	return {l:d10["p"][l]>=d10["k"][l] for l in d10["p"]}

for exp,cut,tyears,prov in EXPS:
	ex=np.isin(reg,prov)
	test=ex&np.isin(yr,tyears)
	train=ex&(yr<cut)
	IMp=Impact("past_" + str(cut))
	m=train|test
	p,s=realise(IMp,m,False)
	pc,sc=clim(IMp,m,lambda ym,Yr:(Yr<cut)&(ym!=Yr))
	g=reg[m]
	tr=train[m]
	Vp,Vc={},{}
	for t in THRS:
		yy=Y[t][m]
		Vp[t]=dict(p=p[t],s=s,k={l:k_train(p[t][l],yy,g,tr) for l in L})
		Vc[t]=dict(p={"clim":pc[t]},s={"clim":sc},k={"clim":k_train(pc[t],yy,g,tr)})
	#expand to all surveys (NaN outside m) so the scoring uses one mask
	for name,VV in [("Past-only linear",Vp),("Past-only clim",Vc)]:
		for t in THRS:
			d={kk:{l:np.full(n,np.nan) for l in v} for kk,v in VV[t].items()}
			for kk in d:
				for l in d[kk]:
					d[kk][l][m]=VV[t][kk][l]
			V.setdefault(name + " " + exp,{})[t]=d
	print(exp,": train",int(train.sum()),"test",int(test.sum()),"surveys; events in test (10/30%):",int(Y[10][test].sum()),int(Y[30][test].sum()),flush=True)
	for variant in ["LOYO mixed (main)","LOYO mixed clim","LOYO linear","LOYO linear clim","Past-only linear " + exp,"Past-only clim " + exp]:
		for t in THRS:
			d=V[variant][t]
			score_rows(exp,t,variant.replace(" " + exp,""),d,test,nested(V[variant][10]) if t==30 else None)
R=pd.DataFrame(rows)
R.to_csv(OUT + "scores.csv",index=False)
#k of the past-only fits (training) vs LOYO, for the record
print(R[(R.stratum=="All")&(R.rule=="k")&(R.lead.isin([0,1,4,7,"clim"]))].pivot_table(index=["experiment","threshold","lead"],columns="variant",values="sedi").round(2).to_string())
print("Saved",OUT + "scores.csv")

#### Figure (as 78): rows = experiment x threshold, columns ROC | SEDI | H | F | false alarm ratio | bias; tuned rule only
#(k at 10%, nested k at 30%; 50% rule in the csv); colour = model; dashed = that model's climatology (its own k) ####
import subprocess
cols=[("roc","ROC area"),("sedi","SEDI"),("hit_rate","Hit rate H"),("false_alarm_rate","False alarm rate F"),
	("false_alarm_ratio","False alarm ratio"),("freq_bias","Frequency bias")]
ylims={"roc":(0.3,1),"sedi":(-0.6,1),"hit_rate":(0,1),"false_alarm_rate":(0,1),"false_alarm_ratio":(0,1),"freq_bias":(0,2.5)}
VAR=[("Past-only linear","Past-only clim","#d62828","Past-only linear (fitted and tuned before the event)"),
	("LOYO linear","LOYO linear clim","#eb9534","Leave-one-year-out linear"),
	("LOYO mixed (main)","LOYO mixed clim","0.15","Leave-one-year-out v2_mixed (main)")]
#2024 >= 30%: only 2 events (not shown; in the csv)
panels=[(e,t) for e in FIGEXPS for t in THRS if (e,t)!=("2024",30)]
plab={(e,t):e + (", all provinces" if e=="2015/16" else ", Tropical Atlantic") + "\nbleaching ≥ " + str(t) + "%" for e,_,_,_ in EXPS for t in THRS}
A=R[(R.stratum=="All")&(R.rule=="k")].copy()
A["lead"]=A.lead.astype(str)
X=np.arange(0,8)
fig,axs=plt.subplots(len(panels),len(cols),figsize=(WIDTH,1.45*len(panels)+0.4),sharex=True)
for i,(e,t) in enumerate(panels):
	for j,(mm,ml) in enumerate(cols):
		ax=axs[i,j]
		for k,(v,vc,c,_) in enumerate(VAR):
			d=A[(A.experiment==e)&(A.threshold==t)&(A.variant==v)&(A.lead!="clim")].copy()
			d["lead"]=d.lead.astype(int)
			d=d.set_index("lead").reindex(X)
			dx=(k-1)*0.12
			ax.plot(X+dx,d[mm],"-",color=c,lw=0.9,marker="o",ms=2.2)
			cv=A[(A.experiment==e)&(A.threshold==t)&(A.variant==vc)&(A.lead=="clim")][mm]
			if len(cv):
				ax.axhline(cv.iloc[0],color=c,ls="--",lw=0.6,zorder=0)
		ax.axhline({"sedi":0,"freq_bias":1,"roc":0.5}.get(mm,np.nan),color="0.6",lw=0.5)
		yl=ylims[mm]
		if mm=="freq_bias":
			top=A[(A.experiment==e)&(A.threshold==t)&A.variant.isin([v for v,_,_,_ in VAR])].freq_bias.max()
			yl=(0,max(2.5,np.ceil(top)+0.5))
		ax.set_ylim(*yl)
		ax.set_xticks(X)
		ax.set_xticklabels(["Obs." if x==0 else str(x) for x in X],fontsize=5.5)
		ax.tick_params(labelsize=6)
		ax.spines[["top","right"]].set_visible(False)
		ax.grid(axis="y",color="0.92",lw=0.5)
		if i==0:
			ax.set_title(ml,fontsize=6.5,pad=4)
		if i==len(panels)-1:
			ax.set_xlabel("Forecast lead month",fontsize=6.5)
	nn=A[(A.experiment==e)&(A.threshold==t)].iloc[0]
	axs[i,0].set_ylabel(plab[(e,t)] + "\nn = " + format(int(nn.n),",") + " (" + format(int(nn.n_events),",") + " events)",fontsize=5.8)
	axs[i,0].text(-0.55,1.04,"abcdef"[i],transform=axs[i,0].transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h=[Line2D([],[],color=c,lw=0.9,marker="o",ms=2.5) for _,_,c,_ in VAR]+[Line2D([],[],color="0.3",ls="--",lw=0.6)]
fig.legend(h,[l for _,_,_,l in VAR]+["Climatology of each model (same rule)"],loc="upper center",ncol=2,frameon=False,fontsize=6.5)
fig.tight_layout(rect=(0,0,1,1-0.32/fig.get_figheight()),h_pad=0.5,w_pad=0.3)
fn="figs/hindcast_validation/v2_mixed/past_only_skill.png"
fig.savefig(fn,dpi=300)
print("Saved",fn)

#### Table: pooled scores at leads 0, 1, 4, 7 (climatology in brackets) ####
f=lambda v:"" if pd.isna(v) else format(v,".2f").replace("-","$-$")
body=[]
for e,t in panels:
	for v,vc,_,lab in VAR:
		for mm,ml in [("roc","ROC"),("sedi","SEDI"),("hit_rate","H"),("false_alarm_rate","F"),("freq_bias","Bias")]:
			d=A[(A.experiment==e)&(A.threshold==t)&(A.variant==v)].set_index("lead")[mm]
			cv=A[(A.experiment==e)&(A.threshold==t)&(A.variant==vc)].set_index("lead")[mm].get("clim",np.nan)
			first=(e + (", all provinces" if e=="2015/16" else ", Tropical Atlantic") + ", $\\geq$ " + str(t) + "\\%") if (v==VAR[0][0] and mm=="roc") else ""
			body.append(" & ".join([first,lab.split(" (")[0].replace("v2_mixed","v2\\_mixed") if mm=="roc" else "",ml]+[f(d.get(str(l))) for l in [0,1,4,7]]+[f(cv)]) + " \\\\")
	body.append("\\hline")
caption=("``No future data'' bleaching validation (exploratory): linear coral reef province impact models fitted only on surveys before the event "
	"(before 2015) with the yes/no k tuned on the same pre-event surveys, against the "
	"leave-one-year-out linear and v2\\_mixed models, on the surveys of the 2015/16 event (2015--2016, all five forecast provinces). Tuned rule (k at 10\\%, nested k at 30\\%); lead 0 = observed DHW; last column: the model's climatology (past-only: "
	"observed DHW of the pre-event years only). Target: observed heat-driven bleaching. No significance tests (one event).")
tex=(r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{19cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{lllrrrrr}
\hline
Experiment & Model & Score & Lead 0 (obs.) & Lead 1 & Lead 4 & Lead 7 & Climatology \\
\hline
""" + "\n".join(body) + r"""
\end{tabular}
\end{minipage}
\end{document}
""")
name="tables/past_only_skill"
open(name + ".tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
for ext in ["aux","log"]:
	os.remove(name + "." + ext)
print("Saved " + name + ".{tex,pdf,jpg}")
