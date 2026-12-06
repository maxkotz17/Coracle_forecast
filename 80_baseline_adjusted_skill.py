import os
import sys
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from impact import Impact,logistic
from skillplots import yesno_metrics

#EXPLORATORY (user 2026-11-03; new files only): hindcast skill of the heat-driven bleaching forecast against a
#baseline-adjusted target instead of total observed bleaching. The forecast is heat-driven bleaching f(DHW) - f(0); the
#observations also contain baseline bleaching (other stressors, survey method, dataset), which the framework excludes by
#design and which differs between provinces (cross-province ranking, Figure 1g). Target: observed % bleached minus the
#survey's zero-DHW baseline from the leave-one-year-out impact model of its province (53, fit without the survey year, so
#no information from the scored year): B = site fixed effect + ecoregion x calendar-month fixed effect + mean year fixed
#effect of that fit + f(0) (sigmoid models; 0 for linear). The year fixed effect of the target year is not removed (unknown
#for that year and carries common heat signal); the mean year effect only fixes the level (the fixed effects are identified
#up to constants that cancel in this sum). Variants: "site" (as above; sites without a fixed effect in that fit, e.g. only
#surveyed in the target year: mean site effect of their ecoregion, else of the province) and "ecoregion" (ecoregion-mean
#site effect for all surveys: less noisy, no site detail); both also from the full fit with all years ("_full", user
#2026-11-03; includes the survey's own year). Event: target >= 10 (heat-driven bleaching >= 10%).
#Scores (forecast leads 0 = observed DHW to 7, and the LOYO climatology of 75), each against total observations (y >= 10)
#and against both adjusted targets on the same surveys: frequency-matched SEDI (in every group the observed number of
#events is called yes from the top of the predicted mean bleaching s; ties share the remaining calls; contingency pooled
#over groups with both outcomes) with groups = all surveys (aggregate), seasons (spatial, all provinces), province-seasons
#(spatial within provinces) and site-seasons over seasons (temporal, within sites: site-season means); ROC area of s.
#Plus the allocation of yes calls across provinces in the within-season ranking (lead 1). No significance tests.
#Outputs: model_outputs/<spec>/baseline_adjusted_{skill,allocation,targets}.csv, tables/baseline_adjusted_skill_<spec>.{tex,pdf,jpg}
#Usage: python 80_baseline_adjusted_skill.py [spec, default v2_mixed]

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
OUT="model_outputs/" + SPEC + "/"
THR=10
P=pd.read_parquet(OUT + "l5yo/survey_prob.parquet")     #leave-out test (user 2026-12-06; the static validation is no longer run)
S=pd.read_csv("data/bleach_validation/surveys_v2.csv",low_memory=False).set_index("survey").loc[P.survey]
C=pd.read_parquet(OUT + "l5yo/clim_loyo_survey.parquet").set_index("survey").loc[P.survey]
F=pd.read_csv(OUT + "fixed_effects.csv.gz",dtype={"level":str,"held_out":str})
IM=Impact(SPEC)
models=IM.model_of(S.coord_id.values)
n=len(P)
yr=P.Date_Year.values
site=S.Site_ID.astype("Int64").astype(str).values
eco=S.Ecoregion_Name.astype(str).values
ecomonth=(S.Ecoregion_Name.astype(str)+"_"+S.Date_Month.astype(int).astype(str)).values
obs=S.Percent_Bleached.values

#Zero-DHW baseline from the leave-one-year-out fit of the survey's province model
site_eco=S.assign(k=site).groupby("k").Ecoregion_Name.first()
B={k:np.full(n,np.nan) for k in ["site","ecoregion","site_full","ecoregion_full","site_full3"]}
#Years per site in the fitting sample: a site fixed effect from a single year equals that survey's residual, so with the
#full fit its adjusted target is the model's own fitted response (leak); "site_full3" uses the own site effect only for
#sites fitted on >= 3 years (else the ecoregion mean)
nyears=pd.read_csv("data/benchmark_bleaching_panel_v2.csv",low_memory=False,usecols=["Site_ID","Date_Year"]).groupby("Site_ID").Date_Year.nunique()
nyears.index=pd.Index(nyears.index).astype("Int64").astype(str)
ny_site=pd.Series(site).map(nyears).fillna(0).values
print("Surveys at sites fitted on >= 3 years:",round(float((ny_site>=3).mean()),3),flush=True)
fill={"site_own":0,"site_eco":0,"site_prov":0,"ecomonth_missing":0}
def baseline(f,idx,th,m):
	"""Site / ecoregion-mean-site baselines (zero DHW) of surveys idx from the fixed effects f and parameters th of one fit."""
	fs=f[f.fe=="Site_ID"].set_index("level").value
	fe=f[f.fe=="Ecoregion_Name^Date_Month"].set_index("level").value
	fy=f[f.fe=="Date_Year"].value.mean()
	eco_mean=fs.groupby(site_eco.reindex(fs.index).values).mean()
	own=pd.Series(site[idx]).map(fs).values
	em=pd.Series(eco[idx]).map(eco_mean).values
	s_eco=np.where(np.isfinite(em),em,fs.mean())
	e=pd.Series(ecomonth[idx]).map(fe).values
	e=np.where(np.isfinite(e),e,fe.mean())
	f0=0.0 if IM.form[m]=="linear" else float(logistic(0,np.clip(th[0],0,100),th[1],max(th[2],0.1)))
	return np.where(np.isfinite(own),own,s_eco)+e+fy+f0,s_eco+e+fy+f0
for (m,Y),idx in pd.Series(np.arange(n)).groupby([models,yr]):
	idx=idx.values
	f=F[(F.model==m)&(F.held_out==str(Y))]
	if len(f)==0:
		continue
	#full-fit variant (user 2026-11-03): fixed effects and parameters of the fit with all years (incl. the survey's year)
	B["site_full"][idx],B["ecoregion_full"][idx]=baseline(F[(F.model==m)&(F.held_out=="full")],idx,IM.full[m],m)
	B["site_full3"][idx]=np.where(ny_site[idx]>=3,B["site_full"][idx],B["ecoregion_full"][idx])
	fs=f[f.fe=="Site_ID"].set_index("level").value
	fe=f[f.fe=="Ecoregion_Name^Date_Month"].set_index("level").value
	fy=f[f.fe=="Date_Year"].value.mean()
	eco_mean=fs.groupby(site_eco.reindex(fs.index).values).mean()
	own=pd.Series(site[idx]).map(fs).values
	em=pd.Series(eco[idx]).map(eco_mean).values
	s_eco=np.where(np.isfinite(em),em,fs.mean())
	s_site=np.where(np.isfinite(own),own,s_eco)
	fill["site_own"]+=int(np.isfinite(own).sum())
	fill["site_eco"]+=int((~np.isfinite(own)&np.isfinite(em)).sum())
	fill["site_prov"]+=int((~np.isfinite(own)&~np.isfinite(em)).sum())
	e=pd.Series(ecomonth[idx]).map(fe).values
	fill["ecomonth_missing"]+=int((~np.isfinite(e)).sum())
	e=np.where(np.isfinite(e),e,fe.mean())
	th=IM.params(m,[Y])[0]
	f0=0.0 if IM.form[m]=="linear" else float(logistic(0,np.clip(th[0],0,100),th[1],max(th[2],0.1)))
	B["site"][idx]=s_site+e+fy+f0
	B["ecoregion"][idx]=s_eco+e+fy+f0
print("Baseline site effects:",fill,flush=True)
ok=np.isfinite(B["site"])&np.isfinite(obs)
targets={"total":obs>=THR,"adj_site":(obs-B["site"])>=THR,"adj_ecoregion":(obs-B["ecoregion"])>=THR,
	"adj_site_full":(obs-B["site_full"])>=THR,"adj_ecoregion_full":(obs-B["ecoregion_full"])>=THR,
	"adj_site_full3":(obs-B["site_full3"])>=THR}
pd.DataFrame({"survey":P.survey.values,"model":models,"obs":obs,**{"B_" + k:v for k,v in B.items()}}).to_csv(OUT + "baseline_adjusted_targets.csv",index=False)

#Scores on the same surveys (with a baseline)
lat=S.Latitude_Degrees.values
season=yr+((lat<0)&(P.Date_Month.values>=7))
D=pd.DataFrame({"model":models,"season":season,"site":site,**{"s_" + str(l):P["s_" + str(l)].values for l in range(8)},
	"clim":C.s_clim.values,**{k:v for k,v in targets.items()}})[ok].reset_index(drop=True)
print(len(D),"surveys; event rates:",{k:round(float(D[k].mean()),3) for k in targets},flush=True)
def fm_sedi(g,score,yy):
	"""Frequency-matched SEDI pooled over groups g (codes) with both outcomes."""
	key=g*1000.0+(100-np.clip(score,-1e3,1e3)/20)          #descending score within group (scores ~ -100..100)
	o=np.argsort(key,kind="stable")
	g,score,yy=g[o],score[o],yy[o]
	key=key[o]
	ng=np.bincount(g)
	start=np.cumsum(ng)-ng
	above=rankdata(key,method="min")-1-start[g]
	tied=rankdata(key,method="max")-rankdata(key,method="min")+1
	npos=np.bincount(g,weights=yy)
	mix=(npos>0)&(npos<ng)
	w=np.clip((npos[g]-above)/tied,0,1)*mix[g]
	h,fa=(w*yy).sum(),(w*~yy).sum()
	P_,N_=(npos*mix).sum(),((ng-npos)*mix).sum()
	return float(yesno_metrics(h,P_-h,fa,N_-fa)["sedi"])
def roc(score,yy):
	r=rankdata(score)
	return (r[yy].sum()-yy.sum()*(yy.sum()+1)/2)/(yy.sum()*(~yy).sum())
rows=[]
cols=["s_" + str(l) for l in range(8)]+["clim"]
for tgt in targets:
	yy=D[tgt].values
	for c in cols:
		lead=-1 if c=="clim" else int(c[2:])
		s=D[c].values
		rows.append(dict(target=tgt,lead=lead,level="aggregate",metric="sedi",value=fm_sedi(np.zeros(len(D),int),s,yy)))
		rows.append(dict(target=tgt,lead=lead,level="aggregate",metric="roc",value=roc(s,yy)))
		rows.append(dict(target=tgt,lead=lead,level="within season",metric="sedi",value=fm_sedi(pd.factorize(D.season)[0],s,yy)))
		rows.append(dict(target=tgt,lead=lead,level="within province-season",metric="sedi",
			value=fm_sedi(pd.factorize(D.model.astype(str)+"_"+D.season.astype(str))[0],s,yy)))
		#temporal within sites: site-season means (event = mean target event share >= 0.5, as site-season mean >= 10% in 75)
		SS=D.groupby(["site","season"]).agg(s=(c,"mean"),e=(tgt,"mean")).reset_index()
		SS=SS[SS.groupby("site").season.transform("nunique")>=2]
		rows.append(dict(target=tgt,lead=lead,level="within site",metric="sedi",value=fm_sedi(pd.factorize(SS.site)[0],SS.s.values,SS.e.values>=0.5)))
R=pd.DataFrame(rows)
R.to_csv(OUT + "baseline_adjusted_skill.csv",index=False)
pd.set_option("display.width",250)
print(R[R.lead.isin([-1,0,1,3,5,7])].pivot_table(index=["level","metric","target"],columns="lead",values="value").round(2).to_string())

#Allocation of yes calls across provinces, within-season ranking, lead 1
al=[]
for tgt in targets:
	yy=D[tgt].values
	calls=np.zeros(len(D))
	for _,g in D.groupby("season"):
		i=g.index.values
		k=int(yy[i].sum())
		if k==0 or k==len(i):
			continue
		s=-g.s_1.values
		r=rankdata(s,method="min")-1
		t=rankdata(s,method="max")-r
		calls[i]=np.clip((k-r)/t,0,1)
	for m,g in D.assign(c=calls,y=yy).groupby("model"):
		al.append(dict(target=tgt,province=m,n=len(g),event_rate=g.y.mean(),calls_per_event=g.c.sum()/max(g.y.sum(),1),hits=(g.c*g.y).sum()))
A=pd.DataFrame(al)
A.to_csv(OUT + "baseline_adjusted_allocation.csv",index=False)
print(A.pivot_table(index="province",columns="target",values=["event_rate","calls_per_event"]).round(2).to_string())

#Table: leads 0, 1, 4, 7 and the climatology, per level and target
lab={"total":"Total bleaching","adj_site":"Adjusted (site, LOYO fit)","adj_ecoregion":"Adjusted (ecoregion, LOYO fit)",
	"adj_site_full":"Adjusted (site, full fit)","adj_ecoregion_full":"Adjusted (ecoregion, full fit)",
	"adj_site_full3":"Adjusted (site if $\\geq$ 3 years, full fit)"}
fmt=lambda v:"" if pd.isna(v) else format(v,".2f").replace("-","$-$")
body=[]
for lev,met in [("aggregate","roc"),("aggregate","sedi"),("within site","sedi"),("within season","sedi"),("within province-season","sedi")]:
	for tgt in targets:
		d=R[(R.level==lev)&(R.metric==met)&(R.target==tgt)].set_index("lead").value
		body.append(" & ".join([(lev.capitalize() + (", ROC area" if met=="roc" else ", SEDI")) if tgt=="total" else "",lab[tgt]]+[fmt(d.get(l)) for l in [0,1,4,7,-1]]) + " \\\\")
	body.append("\\hline")
caption=("EXPLORATORY: hindcast skill of the heat-driven bleaching forecast against total observed bleaching ($\\geq$ 10\\%) and "
	"against baseline-adjusted bleaching (observed minus the zero-DHW baseline of the leave-one-year-out impact model of the "
	"survey's coral reef province: site (or ecoregion-mean site) + ecoregion $\\times$ month + mean year fixed effects + f(0); "
	"adjusted $\\geq$ 10\\%), same " + format(len(D),",") + " surveys. SEDI frequency-matched within groups (observed number of "
	"events called from the highest predicted bleaching). Lead 0: observed DHW; Clim.: leave-one-year-out climatology.")
tex=(r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{19cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{lllllll}
\hline
Level & Target & Lead 0 (obs.) & Lead 1 & Lead 4 & Lead 7 & Clim. \\
\hline
""" + "\n".join(body) + r"""
\end{tabular}
\end{minipage}
\end{document}
""")
os.makedirs("tables",exist_ok=True)
name="tables/baseline_adjusted_skill_" + SPEC
open(name + ".tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
for ext in ["aux","log"]:
	os.remove(name + "." + ext)
print("Saved " + name + ".{tex,pdf,jpg}")
