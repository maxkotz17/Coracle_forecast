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
from skillplots import leads,yesno_metrics
apply_figstyle()

#EXPLORATORY (user 2026-11-15): "no future data" bleaching skill by test year. For every year Y = 2010-2023: linear province models
#fitted only on surveys before Y (101_past_only_fits.R, model_outputs/past_<Y>/), k tuned on the surveys before Y (per province and
#lead, frequency bias 1; 10% and 30%), past-only climatology (observed DHW at the survey location and calendar month in the years
#before Y other than the survey's own, same model and tuning); scored on the surveys of year Y, pooled over the five forecast
#provinces, bleaching >= 30% with the nested k rule (forecast product). Reference: the leave-one-year-out v2_mixed validation (47 / 41
#t30, LOYO k) and its LOYO climatology on the same surveys. Realisations as 47 / 101. Years with fewer than MIN_EV observed events
#(heat-driven bleaching >= 30%, target of the main validation) are flagged "insufficient data" and not scored. No significance tests.
#Mode "after" (user 2026-11-15): test on ALL surveys from year Y onwards (Y-2024; expanding test windows, so the rows overlap and are
#not independent), same training / tuning on years < Y; rows Y = 2010, 2012, ..., 2022 (outputs with suffix _after).
#Usage: python 102_past_only_by_year.py [after]
#Outputs: model_outputs/past_only/scores_by_year[_after].csv, figs/hindcast_validation/v2_mixed/past_only_skill_by_year[_after].png,
#tables/past_only_skill_by_year[_after].{tex,pdf,jpg}

OUT="model_outputs/past_only/"
os.makedirs(OUT,exist_ok=True)
N_REAL=1000
nmem=25
L=[0]+list(leads)
THRS=[10,30]
T=30
MIN_EV=30
import sys
AFTER="after" in sys.argv[1:]
#"p50" (user 2026-11-15): the conservative 50% rule (yes where >= 50% of realisations reach 30%) instead of the nested k, for all
#models and climatologies (no tuning); outputs with suffix _p50
P50="p50" in sys.argv[1:]
SUF=("_after" if AFTER else "") + ("_p50" if P50 else "")
YEARS=list(range(2010,2024,2)) if AFTER else list(range(2010,2024))
PROV=["Caribbean","GBR","NW_Pacific","Coral_Triangle","Western_Indian_Ocean"]
kgrid=np.round(np.arange(0.01,1.0001,0.01),2)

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
Z=np.load(D + "survey_dhw_allyears.npz")
pidx={(int(c),int(mm)):i for i,(c,mm) in enumerate(Z["pairs"])}
PI=np.array([pidx[(int(c),int(mm))] for c,mm in zip(S.coord_id,S.Date_Month)])

def draws(IM):
	rng=np.random.default_rng(1)
	coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
	vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
	rng.multivariate_normal(np.zeros(2),vcov,size=N_REAL)
	return IM.draws(N_REAL,rng)
def realise(IM,m):
	eps=draws(IM)
	models=IM.model_of(S.coord_id.values[m])
	p={t:{} for t in THRS}
	s={}
	for l in L:
		dhw=DHW[l][m][:,member_idx] if l>0 else np.broadcast_to(DHW[0][m],(m.sum(),N_REAL))
		B=IM.bleach(dhw,models,eps=eps)
		for t in THRS:
			p[t][l]=(B>=t).mean(1)
		s[l]=B.mean(1)
	return p,s
def clim(IM,m,cut):
	eps=draws(IM)
	models=IM.model_of(S.coord_id.values[m])
	ym=yr[m]
	pi=PI[m]
	exc={t:np.zeros(m.sum()) for t in THRS}
	tot,cnt=np.zeros(m.sum()),np.zeros(m.sum())
	for j,Yr in enumerate(Z["years"]):
		if Yr>=cut:
			continue
		dhw=Z["obs"][pi,j]
		ok=np.isfinite(dhw)&(ym!=Yr)
		if not ok.any():
			continue
		B=IM.bleach(np.broadcast_to(dhw[ok][:,None],(ok.sum(),N_REAL)),models[ok],eps=eps)
		for t in THRS:
			exc[t][ok]+=(B>=t).sum(1)
		tot[ok]+=np.nansum(B,1)
		cnt[ok]+=np.isfinite(B).sum(1)
	return {t:exc[t]/cnt for t in THRS},tot/cnt
def k_train(p,yy,g,train):
	k=np.full(len(p),0.5)
	for r in np.unique(g):
		tr=train&(g==r)
		if yy[tr].sum()>0:
			fb=np.array([(p[tr]>=kk).sum() for kk in kgrid])/yy[tr].sum()
			k[g==r]=kgrid[np.argmin(np.abs(fb-1))]
	return k
def k_loyo(p,yy):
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
def scores(yes,score,yy):
	mt=yesno_metrics((yes&yy).sum(),(~yes&yy).sum(),(yes&~yy).sum(),(~yes&~yy).sum())
	return dict(roc=auc(score,yy),**{k:float(v) for k,v in mt.items()})

#Reference: LOYO v2_mixed (main), nested k at 30%
P10=pd.read_parquet("model_outputs/v2_mixed/survey_prob.parquet").set_index("survey").reindex(S.survey)
P30=pd.read_parquet("model_outputs/v2_mixed/t30/survey_prob.parquet").set_index("survey").reindex(S.survey)
K10=pd.read_csv("model_outputs/v2_mixed/bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
K30=pd.read_csv("model_outputs/v2_mixed/t30/bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
kk=lambda K,l:K.reindex(list(zip(reg,np.full(n,l),yr))).values
main_yes={l:(P30["p_" + str(l)].values>=0.5) if P50 else (P30["p_" + str(l)].values>=kk(K30,l))&(P10["p_" + str(l)].values>=kk(K10,l)) for l in L}
main_s={l:P30["s_" + str(l)].values for l in L}
C10=pd.read_parquet("model_outputs/v2_mixed/clim_loyo_survey.parquet").set_index("survey").reindex(S.survey)
C30=pd.read_parquet("model_outputs/v2_mixed/t30/clim_loyo_survey.parquet").set_index("survey").reindex(S.survey)
main_cyes=(C30.p_clim.values>=0.5) if P50 else (C30.p_clim.values>=k_loyo(C30.p_clim.values,Y[30]))&(C10.p_clim.values>=k_loyo(C10.p_clim.values,Y[10]))
main_cs=C30.s_clim.values

#Training data of the past-only fits (benchmark panel = 53's sample, five provinces, years < Y): surveys, surveys at DHW >= 4 and with
#>= 30% bleached (total, as fitted)
BP=pd.read_csv("data/benchmark_bleaching_panel_v2.csv",low_memory=False)
BP=BP[BP.region.isin(PROV)]
TRAIN={c:dict(train_n=int((BP.Date_Year<c).sum()),train_dhw4=int(((BP.Date_Year<c)&(BP.DHW>=4)).sum()),
	train_b30=int(((BP.Date_Year<c)&(BP.Percent_Bleached>=30)).sum())) for c in YEARS}
rows=[]
slopes=[]
for cut in YEARS:
	test=(yr>=cut) if AFTER else (yr==cut)
	ev=int(Y[T][test].sum())
	base=dict(year=cut,n=int(test.sum()),n_events=ev,sufficient=ev>=MIN_EV,**TRAIN[cut],
		event_provinces=";".join(r + ":" + str(int((Y[T]&test&(reg==r)).sum())) for r in PROV if (Y[T]&test&(reg==r)).any()))
	IM=Impact("past_" + str(cut))
	slopes.append(dict(year=cut,**{m:float(IM.full[m][0]) for m in PROV}))
	if ev<MIN_EV:
		rows.append(dict(base,variant="insufficient"))
		print(cut,": insufficient data,",ev,"events",flush=True)
		continue
	m=(yr<cut)|test
	p,s=realise(IM,m)
	pc,sc=clim(IM,m,cut)
	g=reg[m]
	tr=(yr<cut)[m]
	te=test[m]
	k={t:{l:k_train(p[t][l],Y[t][m],g,tr) for l in L} for t in THRS}
	kc={t:k_train(pc[t],Y[t][m],g,tr) for t in THRS}
	yy=Y[T][test]
	for l in L:
		yes=(p[30][l]>=0.5) if P50 else (p[30][l]>=k[30][l])&(p[10][l]>=k[10][l])
		rows.append(dict(base,variant="Past-only linear",lead=l,**scores(yes[te],s[l][te],yy)))
		rows.append(dict(base,variant="LOYO mixed (main)",lead=l,**scores(main_yes[l][test],main_s[l][test],yy)))
	yesc=(pc[30]>=0.5) if P50 else (pc[30]>=kc[30])&(pc[10]>=kc[10])
	rows.append(dict(base,variant="Past-only clim",lead="clim",**scores(yesc[te],sc[te],yy)))
	rows.append(dict(base,variant="LOYO mixed clim",lead="clim",**scores(main_cyes[test],main_cs[test],yy)))
	r=pd.DataFrame(rows)
	r=r[(r.year==cut)&(r.lead.isin([1,4,7]))]
	print(cut,":",ev,"events; SEDI leads 1/4/7 past-only",r[r.variant=="Past-only linear"].sedi.round(2).tolist(),
		"main",r[r.variant=="LOYO mixed (main)"].sedi.round(2).tolist(),flush=True)
R=pd.DataFrame(rows)
R.to_csv(OUT + "scores_by_year" + SUF + ".csv",index=False)
pd.DataFrame(slopes).to_csv(OUT + "slopes_by_cutoff.csv",index=False)
print("Saved",OUT + "scores_by_year" + SUF + ".csv")

#### Figure: one row per test year (insufficient years flagged), columns as 78; past-only (red) vs LOYO main (black), dashed =
#climatologies; nested k at 30% ####
import subprocess
cols=[("roc","ROC area"),("sedi","SEDI"),("hit_rate","Hit rate H"),("false_alarm_rate","False alarm rate F"),
	("false_alarm_ratio","False alarm ratio"),("freq_bias","Frequency bias")]
ylims={"roc":(0.3,1),"sedi":(-0.5,1),"hit_rate":(0,1),"false_alarm_rate":(0,1),"false_alarm_ratio":(0,1),"freq_bias":(0,3)}
VAR=[("Past-only linear","Past-only clim","#d62828","Past-only linear (fitted " + ("" if P50 else "and tuned ") + "on earlier years)"),
	("LOYO mixed (main)","LOYO mixed clim","0.15","Leave-one-year-out v2_mixed (main)")]
X=np.arange(0,8)
#Only years with enough events (user 2026-11-15: insufficient years dropped from the figure; listed in the table)
FY=[c for c in YEARS if R[R.year==c].sufficient.iloc[0]]
fig,axs=plt.subplots(len(FY),len(cols),figsize=(WIDTH,0.95*len(FY)+0.5),sharex=True)
for i,cut in enumerate(FY):
	d0=R[R.year==cut]
	b=d0.iloc[0]
	for j,(mm,ml) in enumerate(cols):
		ax=axs[i,j]
		ax.set_ylim(*ylims[mm])
		ax.set_xticks(X)
		ax.set_xticklabels(["Obs." if x==0 else str(x) for x in X],fontsize=5)
		ax.tick_params(labelsize=5.5,length=2)
		ax.spines[["top","right"]].set_visible(False)
		if i==0:
			ax.set_title(ml,fontsize=6.5,pad=4)
		if i==len(FY)-1:
			ax.set_xlabel("Forecast lead month",fontsize=6)
		ax.grid(axis="y",color="0.92",lw=0.5)
		ax.axhline({"sedi":0,"freq_bias":1,"roc":0.5}.get(mm,np.nan),color="0.6",lw=0.5)
		for v,vc,c,_ in VAR:
			d=d0[(d0.variant==v)].copy()
			d["lead"]=d.lead.astype(int)
			d=d.set_index("lead").reindex(X)
			ax.plot(X,d[mm],"-",color=c,lw=0.8,marker="o",ms=1.8)
			cv=d0[d0.variant==vc][mm]
			if len(cv) and np.isfinite(cv.iloc[0]):
				ax.axhline(cv.iloc[0],color=c,ls="--",lw=0.6,zorder=0)

fig.legend([Line2D([],[],color=c,lw=0.8,marker="o",ms=2.5) for _,_,c,_ in VAR]+[Line2D([],[],color="0.3",ls="--",lw=0.6)],
	[l for _,_,_,l in VAR]+["Climatology of each model (same rule)"],loc="upper center",ncol=3,frameon=False,fontsize=6.3)
fig.tight_layout(rect=(0.115,0,1,1-0.3/fig.get_figheight()),h_pad=0.4,w_pad=0.3)
#Row labels (horizontal, left margin): year, training data (surveys, at DHW >= 4) and test data (surveys, events)
for i,cut in enumerate(FY):
	b=R[R.year==cut].iloc[0]
	p=axs[i,0].get_position()
	fig.text(0.008,(p.y0+p.y1)/2,str(cut) + ("–" + str(int(yr.max())) if AFTER else ""),fontsize=7,fontweight="bold",ha="left",va="bottom")
	fig.text(0.008,(p.y0+p.y1)/2-0.003,"Train: " + format(int(b.train_n),",") + "\n  (" + format(int(b.train_dhw4),",") + " DHW ≥ 4)\nTest: "
		+ format(int(b.n),",") + "\n  (" + format(int(b.n_events),",") + " ≥ 30%)",fontsize=5.3,ha="left",va="top",linespacing=1.15)
fn="figs/hindcast_validation/v2_mixed/past_only_skill_by_year" + SUF + ".png"
fig.savefig(fn,dpi=300)
print("Saved",fn)

#### Table: SEDI and bias at leads 1, 4, 7 per year (climatology), and the past-only slopes ####
f=lambda v:"" if pd.isna(v) else format(v,".2f").replace("-","$-$")
SL=pd.DataFrame(slopes).set_index("year")
body=[]
for cut in YEARS:
	d0=R[R.year==cut]
	b=d0.iloc[0]
	sl=" / ".join(format(SL.loc[cut,m],".1f") for m in PROV)
	tr=[format(int(b.train_n),","),format(int(b.train_dhw4),","),format(int(b.train_b30),",")]
	if not b.sufficient:
		body.append(" & ".join([str(cut)]+tr+[format(int(b.n),","),str(int(b.n_events)),sl,"\\multicolumn{8}{l}{insufficient data}"]) + " \\\\")
		continue
	cells=[]
	for v,vc in [("Past-only linear","Past-only clim"),("LOYO mixed (main)","LOYO mixed clim")]:
		d=d0[d0.variant==v].copy()
		d["lead"]=d.lead.astype(int)
		d=d.set_index("lead")
		cells+=[f(d.sedi.get(l)) for l in [1,4,7]]+[f(d0[d0.variant==vc].sedi.iloc[0])]
	body.append(" & ".join([str(cut)]+tr+[format(int(b.n),","),str(int(b.n_events)),sl]+cells) + " \\\\")
caption=("``No future data'' bleaching skill by test year (exploratory): for each year, linear coral reef province impact models fitted "
	"and the yes/no k tuned only on surveys of earlier years, scored on " + ("all surveys from that year to " + str(int(yr.max())) + " (expanding windows: rows overlap)" if AFTER else "that year's surveys") + " (five forecast provinces pooled; heat-driven "
	"bleaching $\\geq$ 30\\%, " + ("50\\% rule: $\\geq$ 50\\% of realisations, no tuning" if P50 else "nested k rule") + "), against the leave-one-year-out v2\\_mixed validation on the same surveys. SEDI at leads 1, 4 "
	"and 7 and of each model's climatology (past-only: earlier years only). Slopes of the past-only fits (\\% per DHW): Tropical Atlantic / "
	"GBR / NW Pacific / Coral Triangle / Western Indian Ocean. Training: surveys of the fitting sample before the year (five provinces), "
	"those at DHW $\\geq$ 4 and with $\\geq$ 30\\% bleached (total); test events: heat-driven bleaching $\\geq$ 30\\%. Years with fewer "
	"than " + str(MIN_EV) + " events are not scored.")
tex=(r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{25cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{rrrrrrlrrrrrrrr}
\hline
 & \multicolumn{3}{c}{Training (years before)} & \multicolumn{2}{c}{Test (year)} & & \multicolumn{4}{c}{Past-only linear} & \multicolumn{4}{c}{Leave-one-year-out v2\_mixed} \\
Year & Surveys & DHW $\geq$ 4 & $\geq$ 30\% & Surveys & Events & Past-only slopes & L1 & L4 & L7 & Clim. & L1 & L4 & L7 & Clim. \\
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
""")
name="tables/past_only_skill_by_year" + SUF
open(name + ".tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
for ext in ["aux","log"]:
	os.remove(name + "." + ext)
print("Saved " + name + ".{tex,pdf,jpg}")
