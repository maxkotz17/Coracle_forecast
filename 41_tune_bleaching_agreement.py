import numpy as np
import pandas as pd
import sys
import os
#Optional argument: impact-model specification of 53 (v2_mixed / v2_linear; impact.py): v2 survey sample (26 v2),
#regional models (LOYO parameters + full-fit covariance draws), outputs in model_outputs/<spec>/ and
#figs/hindcast_validation/<spec>/. Without it: coracle_v1 (global model, Coracle sample), outputs as before.
SPEC=sys.argv[1] if len(sys.argv)>1 else None
OUT="model_outputs/" + (SPEC + "/" if SPEC else "")
FIG="figs/hindcast_validation/" + (SPEC + "/" if SPEC else "")
os.makedirs(FIG,exist_ok=True)
VTAG="v2" if SPEC else "allpop"
#Optional argument "t20" (after the spec): bleaching threshold 20% instead of 10%; outputs in <spec>/t20/ subfolders
from impact import threshold_arg
THR_ARG,TSUB=threshold_arg(sys.argv[2:])
#DHW product (user 2026-11-20): argument l5yo -> leave-5-years-out bias-adjusted hindcast DHW (103 fit=l5yo,
#data/bleach_validation/l5yo/), outputs in model_outputs/<spec>/l5yo/[t<N>/]; impact models, k and climatology leave-one-year-out as before
from coracle_utils import product_arg
PROD,PSUB=product_arg(sys.argv[2:])
if PSUB:
	OUT+=PSUB
	FIG+=PSUB
	os.makedirs(OUT,exist_ok=True)
	os.makedirs(FIG,exist_ok=True)
T20=THR_ARG!=10   #(name kept) True for any non-default threshold "t<N>"
if T20:
	OUT+=TSUB
	FIG+=TSUB
	os.makedirs(OUT,exist_ok=True)
	os.makedirs(FIG,exist_ok=True)
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skillplots import leads,yesno_metrics
apply_figstyle()

#EXPLORATORY: tuning the member-agreement level k of the yes/no bleaching forecast to correct its under-calling.
#As in the forecast products (19_pixels_aggregate.py), predicted heat-driven bleaching is evaluated over N_REAL=1000
#realisations, each one hindcast member (cycling over the 25 members) x one draw of the global impact-model
#coefficients; a survey is forecast "yes" when >= k of realisations predict >= 10% bleaching (products: k = 0.5).
#Lead 0 = observed DHW (realisations differ only in the coefficient draw).
#Out of sample throughout:
# - coefficients: leave-one-year-out fits (37; each survey uses the fit without its own year), drawn with the full-fit
#   Conley covariance (the LOYO covariances are not stored)
# - k: chosen per lead by leave-one-year-out so that frequency bias = 1 on the other years, then applied to the
#   held-out year (the training years' predictions use fits that include the held-out year; minor leakage via the
#   coefficients only)
#Compared rules: ensemble mean of slope x DHW >= 10% (central LOYO coefficients; the rule of 31/40), >= 50% of
#realisations (product rule), tuned k. Scores (SEDI reported; hit rate, false alarm ratio, frequency bias) for all /
#El Nino / non-El Nino surveys; 95% intervals by resampling survey years (k held fixed, so tuning uncertainty is not
#included). Also per region (tuned-k rule, global k). Writes only new files: model_outputs/bleaching_agreement_*.csv,
#figs/hindcast_validation/bleaching_agreement_tuning.png.
#Run locally.

N_REAL=1000
thr=THR_ARG
nboot=500
rng=np.random.default_rng(1)
D="data/bleach_validation/"
S=pd.read_csv(D + "surveys_" + VTAG + ".csv",low_memory=False).merge(pd.read_csv(D + "survey_clim_dhw" + ("_v2" if SPEC else "") + ".csv"),on="survey")
if SPEC:
	from impact import drop_excluded
	S=drop_excluded(S)  #targeted exclusions of 65 (v2 sample only)
	#All thresholds on all surveys of provinces with a bleaching model (user 2026-11-03). The forecast products use the k
	#tuned at 10% for every threshold (19, 75), so the k of higher thresholds written here are for reference only
F=pd.read_parquet(D + PSUB + "survey_forecast_dhw_" + VTAG + ".parquet")
#Member DHW per survey and lead: surveys x leads x 25 members (sample of 31: all leads available)
Fm=F.pivot_table(index="survey",columns=["lead_month","member"],values="dhw")
S=S[S.survey.isin(Fm.dropna().index)&S.obs_cell.notna()&S.clim_dhw.notna()].reset_index(drop=True)
Fm=Fm.loc[S.survey]
nmem=25
DHW={l:Fm[l].values for l in leads}
DHW[0]=S.obs_cell.values[:,None]
#v2 specs: observed heat-driven bleaching (user 2026-11-03; zero-DHW baseline of the province model removed, impact.py)
if SPEC:
	from impact import heat_driven_obs
	y=heat_driven_obs(S,SPEC)>=thr
else:
	y=(S.Percent_Bleached>=thr).values
t=pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M")
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
elnino=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")) for a,b in windows],axis=0)
strata={"All":np.ones(len(S),bool),"El Nino":elnino,"non-El Nino":~elnino}
print(len(S),"surveys,",y.sum(),"with >= 10% bleaching")

#Coefficients: LOYO central values per survey year + shared draws from the Conley covariance
L=pd.read_csv("model_outputs/global_linear_lat_coefs_loyo.csv").set_index("Date_Year")
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
eps=rng.multivariate_normal(np.zeros(2),vcov,size=N_REAL)
b0=S.Date_Year.map(L.b_DHW).values
b1=S.Date_Year.map(L.b_DHW_abs_lat).values
alat=S.Latitude_Degrees.abs().values
slope_central=b0+b1*alat
slope_real=(b0[:,None]+eps[None,:,0])+(b1[:,None]+eps[None,:,1])*alat[:,None]
pred_real=lambda dhw:slope_real*dhw
pred_central=lambda dhw:slope_central[:,None]*dhw
if SPEC:
	from impact import Impact
	IM=Impact(SPEC)
	models=IM.model_of(S.coord_id.values)
	eps_m=IM.draws(N_REAL,rng)
	pred_real=lambda dhw:IM.bleach(np.broadcast_to(dhw,(len(S),N_REAL)),models,years=S.Date_Year.values,eps=eps_m)
	pred_central=lambda dhw:IM.bleach(dhw,models,years=S.Date_Year.values)
member_idx=np.arange(N_REAL)%nmem

#Fraction of realisations predicting >= 10%, and the ensemble-mean score, per lead
frac,emean={},{}
for l in [0]+list(leads):
	dhw=DHW[l][:,member_idx] if l>0 else DHW[0]
	frac[l]=(pred_real(dhw)>=thr).mean(1)
	emean[l]=pred_central(DHW[l]).mean(1)

#k grid: yes = frac >= k
kgrid=np.round(np.arange(0.01,1.0001,0.01),2)
def freq_bias_curve(f,yy):
	return np.array([(f>=k).sum() for k in kgrid])/yy.sum()

#In-sample curves of the scores against k (for the figure), all surveys
curves=[]
for l in [0]+list(leads):
	for k in kgrid:
		p=frac[l]>=k
		m=yesno_metrics((p&y).sum(),(~p&y).sum(),(p&~y).sum(),(~p&~y).sum())
		curves.append(dict(lead=l,k=k,**{n:float(v) for n,v in m.items()}))
curves=pd.DataFrame(curves)
curves.to_csv(OUT + "bleaching_agreement_curves.csv",index=False)

#Leave-one-year-out choice of k (frequency bias closest to 1 on the other years)
years=np.sort(S.Date_Year.unique())
tuned=[]
yes_tuned={}
for l in [0]+list(leads):
	yt=np.zeros(len(S),bool)
	for yr in years:
		tr=S.Date_Year.values!=yr
		k=kgrid[np.argmin(np.abs(freq_bias_curve(frac[l][tr],y[tr])-1))]
		yt[~tr]=frac[l][~tr]>=k
		tuned.append(dict(lead=l,held_out_year=yr,k=k))
	yes_tuned[l]=yt
tuned=pd.DataFrame(tuned)
#k from all years (reported for reference, e.g. for the products)
kall=pd.DataFrame([dict(lead=l,k_all_years=kgrid[np.argmin(np.abs(freq_bias_curve(frac[l],y)-1))]) for l in [0]+list(leads)])
tuned.to_csv(OUT + "bleaching_agreement_k_loyo.csv",index=False)
ksum=tuned.groupby("lead").k.agg(["mean","min","max"]).reset_index().merge(kall,on="lead")
print("Tuned k (LOYO folds) and k from all years")
print(ksum.round(3).to_string(index=False))

#Regionally tuned k (spec runs): k tuned as above but separately within each coral reef province with a bleaching model (user
#2026-10-30; skillplots.bleach_regions; before: GBR, Caribbean, Coral Triangle, other regions pooled)
if SPEC:
	reg=S.coord_id.map(pd.read_csv("data/location_regions.csv").set_index("coord_id").region)
	tgroup=reg.astype(str).values
	yes_regk={}
	treg=[]
	for l in [0]+list(leads):
		yt=np.zeros(len(S),bool)
		for g in np.unique(tgroup):
			gi=tgroup==g
			for yr in np.unique(S.Date_Year.values[gi]):
				tr=gi&(S.Date_Year.values!=yr)
				te=gi&(S.Date_Year.values==yr)
				k=kgrid[np.argmin(np.abs(freq_bias_curve(frac[l][tr],y[tr])-1))] if y[tr].sum()>0 else 0.5
				yt[te]=frac[l][te]>=k
				treg.append(dict(group=g,lead=l,held_out_year=yr,k=k))
		yes_regk[l]=yt
	treg=pd.DataFrame(treg)
	treg.to_csv(OUT + "bleaching_agreement_k_regional.csv",index=False)
	#k per region and lead from all years (frequency bias = 1 over all surveys of the region): the rule applied to the
	#forecasts (19 <tag> <spec>; user 2026-10-30)
	kreg_all=pd.DataFrame([dict(group=g,lead=l,k=kgrid[np.argmin(np.abs(freq_bias_curve(frac[l][tgroup==g],y[tgroup==g])-1))]
		if y[tgroup==g].sum()>0 else 0.5) for g in np.unique(tgroup) for l in [0]+list(leads)])
	kreg_all.to_csv(OUT + "bleaching_agreement_k_regional_allyears.csv",index=False)
	print("Regionally tuned k from all years (forecast rule)")
	print(kreg_all.pivot(index="group",columns="lead",values="k").to_string())
	print("Regionally tuned k (median over LOYO folds)")
	print(treg.groupby(["group","lead"]).k.median().unstack().round(2).to_string())

#Scores of the three rules, year-resampled intervals (same resamples for all rules, strata and leads)
uyears,year_idx=np.unique(S.Date_Year.values,return_inverse=True)
Wy=np.stack([np.bincount(rng.integers(0,len(uyears),len(uyears)),minlength=len(uyears)) for i in range(nboot)]).astype(float)
rules={"Ensemble mean":lambda l:emean[l]>=thr,"50% of realisations":lambda l:frac[l]>=0.5,"Tuned k":lambda l:yes_tuned[l]}
if SPEC:
	rules["Tuned k (regional)"]=lambda l:yes_regk[l]
rows=[]
for rule,f in rules.items():
	for l in [0]+list(leads):
		p=f(l)
		for k,sel in strata.items():
			yy=y[sel]
			cats=np.stack([p[sel]&yy,~p[sel]&yy,p[sel]&~yy,~p[sel]&~yy],axis=1).astype(float)
			C=np.zeros((len(uyears),4))
			np.add.at(C,year_idx[sel],cats)
			point=yesno_metrics(*C.sum(0))
			Cb=Wy@C
			boot=yesno_metrics(Cb[:,0],Cb[:,1],Cb[:,2],Cb[:,3])
			for name,v in point.items():
				rows.append(dict(rule=rule,lead=l,stratum=k,metric=name,value=float(v),lo=np.nanquantile(boot[name],0.025),
					hi=np.nanquantile(boot[name],0.975),n_yes=int(p[sel].sum())))
Q=pd.DataFrame(rows)
Q.to_csv(OUT + "bleaching_agreement_scores.csv",index=False)
pd.set_option("display.width",250)
print(Q[Q.lead.isin([0,1,4,7])&Q.metric.isin(["hit_rate","false_alarm_ratio","freq_bias","sedi"])].pivot_table(
	index=["stratum","metric","rule"],columns="lead",values="value").round(3).to_string())

#Tuned-k rule per region (global k; Fig. 1e regions and all surveys), year-resampled, for 40_yesno_skill.py regions
#tuned. Uses its own resampling draws (after the stratum scores, which are unaffected).
from skillplots import bleach_regions as fig_regions
S=S.merge(pd.read_csv("data/location_regions.csv")[["coord_id","region"]],on="coord_id",how="left")
groups={"All":np.ones(len(S),bool)}
for r in fig_regions:
	sel=(S.region==r).values
	if y[sel].sum()>=10 and (~y[sel]).sum()>=10:
		groups[r]=sel
	#Within El Nino windows (user 2026-10-30: El Nino regional skill in the main figure); key "<region>|El Nino"
	sel=sel&elnino
	if y[sel].sum()>=10 and (~y[sel]).sum()>=10:
		groups[r + "|El Nino"]=sel
Wr=np.stack([np.bincount(rng.integers(0,len(uyears),len(uyears)),minlength=len(uyears)) for i in range(nboot)]).astype(float)
rrules={"Tuned k":yes_tuned}
if SPEC:
	rrules={"50% of realisations":{l:frac[l]>=0.5 for l in [0]+list(leads)},"Tuned k":yes_tuned,"Tuned k (regional)":yes_regk}
rows=[]
for rule,yes in rrules.items():
	for l in [0]+list(leads):
		p=yes[l]
		for g,sel in groups.items():
			yy=y[sel]
			cats=np.stack([p[sel]&yy,~p[sel]&yy,p[sel]&~yy,~p[sel]&~yy],axis=1).astype(float)
			C=np.zeros((len(uyears),4))
			np.add.at(C,year_idx[sel],cats)
			point=yesno_metrics(*C.sum(0))
			Cb=Wr@C
			boot=yesno_metrics(Cb[:,0],Cb[:,1],Cb[:,2],Cb[:,3])
			for name,v in point.items():
				rows.append(dict(**({"rule":rule} if SPEC else {}),group=g,lead=l,metric=name,value=float(v),lo=np.nanquantile(boot[name],0.025),
					hi=np.nanquantile(boot[name],0.975),n=int(sel.sum()),n_bleached=int(yy.sum())))
pd.DataFrame(rows).to_csv(OUT + "bleaching_agreement_scores_by_region.csv",index=False)

#### Figure ####
# a-e: scores against k (in-sample, all surveys; leads 0, 1, 4, 7), with the k giving frequency bias = 1
# f: tuned k by lead (mean and range over LOYO folds)
# g-k, l-p: scores by lead for the three rules, all surveys and El Nino surveys
lcol={0:"k",1:"#2a78d6",4:"#eda100",7:"#e87ba4"}
lname={0:"Obs. DHW",1:"Lead 1",4:"Lead 4",7:"Lead 7"}
rcol={"Ensemble mean":"0.55","50% of realisations":"#6250d6","Tuned k":"#eb6834","Tuned k (regional)":"#1baf7a"}
metrics=[("freq_bias","Frequency bias",1),("hit_rate","Hit rate",None),("false_alarm_rate","False alarm rate",None),("false_alarm_ratio","False alarm ratio",None),("sedi","SEDI",0)]
fig,axs=plt.subplots(3,6,figsize=(WIDTH*6/5,6.4))
for j,(m,lab,ref) in enumerate(metrics):
	ax=axs[0,j]
	for l in lcol:
		c=curves[curves.lead==l]
		ax.plot(c.k,c[m],color=lcol[l],lw=1.1,label=lname[l])
		kk=kall.set_index("lead").k_all_years[l]
		ax.plot(kk,c.set_index("k")[m].reindex([kk]).values[0],"o",color=lcol[l],ms=3)
	ax.axvline(0.5,color="0.8",lw=0.6,ls=":")
	if ref is not None:
		ax.axhline(ref,color="0.6",lw=0.6,ls=":")
	ax.set_xlabel("Agreement level k")
	ax.set_ylabel(lab)
	ax.set_xlim(0,1)
axs[0,0].set_ylim(0,3)
axs[0,2].set_ylim(0,1)
axs[0,0].legend(frameon=False,fontsize=6,loc="upper right")
ax=axs[0,5]
ax.errorbar(np.where(ksum.lead==0,-0.6,ksum.lead),ksum["mean"],yerr=[ksum["mean"]-ksum["min"],ksum["max"]-ksum["mean"]],fmt="o",color="#eb6834",ms=3,elinewidth=0.9)
ax.axhline(0.5,color="0.6",lw=0.6,ls=":")
ax.set_xticks([-0.6]+list(leads))
ax.set_xticklabels(["Obs."]+[str(l) for l in leads])
ax.axvline(0.2,color="0.85",lw=0.6)
ax.set_xlabel("Forecast lead month")
ax.set_ylabel("Tuned agreement level k")
ax.set_ylim(0,1)
for r,st in [(1,"All"),(2,"El Nino")]:
	for j,(m,lab,ref) in enumerate(metrics):
		ax=axs[r,j]
		for i,rule in enumerate(rules):
			d=Q[(Q.rule==rule)&(Q.stratum==st)&(Q.metric==m)].sort_values("lead")
			x=np.where(d.lead==0,-0.6,d.lead)+(i-1)*0.12
			ax.errorbar(x,d.value,yerr=[d.value-d.lo,d.hi-d.value],fmt="o-",color=rcol[rule],ms=2.5,lw=1.0,elinewidth=0.7,label=rule)
		if ref is not None:
			ax.axhline(ref,color="0.6",lw=0.6,ls=":")
		ax.axvline(0.2,color="0.85",lw=0.6)
		ax.set_xticks([-0.6]+list(leads))
		ax.set_xticklabels(["Obs."]+[str(l) for l in leads])
		ax.set_xlabel("Forecast lead month")
		ax.set_ylabel(lab)
	axs[r,0].set_ylim(0,2)
	for j in [1,2]:
		axs[r,j].set_ylim(0,1)
	axs[r,3].set_ylim(0,1)
	axs[r,4].set_ylim(-0.1,1)
	axs[r,5].set_visible(False)
	axs[r,0].text(-0.62,0.5,"All surveys" if st=="All" else "El Niño",transform=axs[r,0].transAxes,rotation=90,va="center",ha="center",
		fontsize=7,fontweight="bold")
axs[0,0].text(-0.62,0.5,"All surveys",transform=axs[0,0].transAxes,rotation=90,va="center",ha="center",fontsize=7,fontweight="bold")
h,l=axs[1,0].get_legend_handles_labels()
fig.legend(h,l,loc="center",bbox_to_anchor=(0.92,0.33),frameon=False,fontsize=7,title="Yes/no rule",title_fontsize=7)
for i,ax in enumerate([a for a in axs.ravel() if a.get_visible()]):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.tick_params(labelsize=6)
	ax.xaxis.label.set_size(6)
	ax.text(-0.02,1.04,"abcdefghijklmnop"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.tight_layout(rect=(0.045,0,1,1),w_pad=0.5)
fig.savefig(FIG + "bleaching_agreement_tuning.png",dpi=300)
print("Saved figs/hindcast_validation/bleaching_agreement_tuning.png")
