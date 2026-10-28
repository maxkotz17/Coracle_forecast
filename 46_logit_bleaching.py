import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skillplots import leads,yesno_metrics
apply_figstyle()

#EXPLORATORY: bleaching forecasts from the logistic impact model (45: P(bleaching >= 10%) ~ DHW + DHW:|lat| with
#random intercepts for site, year and ecoregion x month), cross-validated by leave-one-year-out (each survey year scored
#with the fit without that year) and compared with the linear-model rules (44).
#Forecast probability P = mean over N_REAL=1000 realisations (hindcast member, cycling, x draw of the three logit
#coefficients from their LOYO covariance) of the predicted probability; the held-out year's random effect is 0
#("an average year"). Variants:
# - ecoregion-month: site effect 0 (the average site; applicable at all reef locations) + ecoregion x month effect
# - own site: the survey site's own effect where it is in the training fit (upper bound)
#Unseen ecoregion-months or sites get 0. Rules: yes when P >= 0.5, or P >= a threshold tuned (LOYO) to frequency bias 1.
#Scores (year-resampled): ROC area of P (paired difference to the climatological-DHW forecast), SEDI, hit rate,
#false alarm ratio, frequency bias; calibration: sum of P / number of bleached surveys and a reliability diagram.
#Writes only new files: model_outputs/logit_bleaching_*.csv, figs/hindcast_validation/logit_bleaching.png. Run locally after 45 and 44.

N_REAL=1000
thr=10
nboot=500
rng=np.random.default_rng(1)
D="data/bleach_validation/"

#### Survey sample and member DHW (as 41/44) ####
S=pd.read_csv(D + "surveys_allpop.csv",low_memory=False).merge(pd.read_csv(D + "survey_clim_dhw.csv"),on="survey")
F=pd.read_parquet(D + "survey_forecast_dhw_allpop.parquet")
Fm=F.pivot_table(index="survey",columns=["lead_month","member"],values="dhw")
S=S[S.survey.isin(Fm.dropna().index)&S.obs_cell.notna()&S.clim_dhw.notna()].reset_index(drop=True)
Fm=Fm.loc[S.survey]
nmem=25
member_idx=np.arange(N_REAL)%nmem
DHW={l:Fm[l].values[:,member_idx] for l in leads}
DHW[0]=np.repeat(S.obs_cell.values[:,None],N_REAL,axis=1)
DHW[-1]=np.repeat(S.clim_dhw.values[:,None],N_REAL,axis=1)
y=(S.Percent_Bleached>=thr).values
t=pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M")
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
elnino=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")) for a,b in windows],axis=0)
strata={"All":np.ones(len(S),bool),"El Nino":elnino,"non-El Nino":~elnino}
alat=S.Latitude_Degrees.abs().values

#### LOYO logit coefficients, draws and random effects per survey ####
C=pd.read_csv("model_outputs/logit_loyo_coefs.csv",dtype={"held_out":str}).set_index("held_out")
RE=pd.read_csv("model_outputs/logit_loyo_re.csv.gz",dtype={"held_out":str,"level":str})
z=rng.standard_normal((N_REAL,3))
b0=np.zeros((len(S),N_REAL))
b1=np.zeros((len(S),N_REAL))
b2=np.zeros((len(S),N_REAL))
u_em=np.zeros(len(S))
u_site=np.zeros(len(S))
key_em=S.Ecoregion_Name + "_" + S.Date_Month.astype(int).astype(str)
key_site=S.Site_ID.round().astype("Int64").astype(str)
for yr in np.unique(S.Date_Year):
	sel=(S.Date_Year==yr).values
	c=C.loc[str(yr)]
	V=np.array([[c.v11,c.v12,c.v13],[c.v12,c.v22,c.v23],[c.v13,c.v23,c.v33]])
	draws=np.array([c.b0,c.b_DHW,c.b_DHW_abs_lat])[None,:]+z@np.linalg.cholesky(V).T
	b0[sel],b1[sel],b2[sel]=draws[:,0],draws[:,1],draws[:,2]
	r=RE[RE.held_out==str(yr)]
	em=r[r.term=="ecomonth"].set_index("level").value
	st=r[r.term=="site"].set_index("level").value
	u_em[sel]=em.reindex(key_em[sel]).fillna(0).values
	u_site[sel]=st.reindex(key_site[sel]).fillna(0).values
print("Surveys with an ecoregion-month effect:",int((u_em!=0).sum()),"| with an own-site effect:",int((u_site!=0).sum()),"of",len(S))

def prob(l,variant):
	"""Mean predicted probability over realisations."""
	u=u_em + (u_site if variant=="own" else 0)
	eta=b0+(b1+b2*alat[:,None])*DHW[l]+u[:,None]
	return (1/(1+np.exp(-eta))).mean(1)
P={(v,l):prob(l,v) for v in ["em","own"] for l in [-1,0]+list(leads)}
vname={"em":"Logit, ecoregion-month","own":"Logit, own site"}

#### Rules ####
years=np.sort(S.Date_Year.unique())
pgrid=np.round(np.arange(0.01,0.991,0.01),2)
def tuned_yes(p):
	yt=np.zeros(len(S),bool)
	ks=[]
	for yr in years:
		tr=S.Date_Year.values!=yr
		fb=np.array([(p[tr]>=k).sum() for k in pgrid])/y[tr].sum()
		k=pgrid[np.argmin(np.abs(fb-1))]
		yt[~tr]=p[~tr]>=k
		ks.append(k)
	return yt,np.mean(ks)
rules,ktab={},[]
for v in ["em","own"]:
	for l in [0]+list(leads):
		rules[(vname[v] + ", P >= 0.5",l)]=P[(v,l)]>=0.5
		if v=="em":
			rules[(vname[v] + ", tuned",l)],k=tuned_yes(P[(v,l)])
			ktab.append(dict(lead=l,mean_threshold=k))
ktab=pd.DataFrame(ktab)
print("Mean LOYO-tuned probability threshold (frequency bias 1):",ktab.set_index("lead").mean_threshold.round(3).to_dict())

#### Scores, year-resampled ####
uyears,year_idx=np.unique(S.Date_Year.values,return_inverse=True)
Wy=np.stack([np.bincount(rng.integers(0,len(uyears),len(uyears)),minlength=len(uyears)) for i in range(nboot)]).astype(float)
def auc_fast(score,yy,w):
	u,inv=np.unique(score,return_inverse=True)
	p=np.bincount(inv,weights=w*yy,minlength=len(u))
	n=np.bincount(inv,weights=w*(~yy),minlength=len(u))
	return (p*(np.cumsum(n)-n+0.5*n)).sum()/(p.sum()*n.sum())
rows=[]
for (rule,l),p in rules.items():
	for k,sel in strata.items():
		yy=y[sel]
		cats=np.stack([p[sel]&yy,~p[sel]&yy,p[sel]&~yy,~p[sel]&~yy],axis=1).astype(float)
		Cc=np.zeros((len(uyears),4))
		np.add.at(Cc,year_idx[sel],cats)
		point=yesno_metrics(*Cc.sum(0))
		Cb=Wy@Cc
		boot=yesno_metrics(Cb[:,0],Cb[:,1],Cb[:,2],Cb[:,3])
		for name,v in point.items():
			rows.append(dict(rule=rule,lead=l,stratum=k,metric=name,value=float(v),lo=np.nanquantile(boot[name],0.025),
				hi=np.nanquantile(boot[name],0.975)))
for v in ["em","own"]:
	for k,sel in strata.items():
		yy=y[sel]
		bt={l:np.array([auc_fast(P[(v,l)][sel],yy,Wy[i][year_idx[sel]]) for i in range(nboot)]) for l in [-1,0]+list(leads)}
		for l in [-1,0]+list(leads):
			d=bt[l]-bt[-1]
			rows.append(dict(rule=vname[v],lead=l,stratum=k,metric="roc",value=auc_fast(P[(v,l)][sel],yy,np.ones(sel.sum())),
				lo=np.nanquantile(bt[l],0.025),hi=np.nanquantile(bt[l],0.975),
				diff_lo=np.nanquantile(d,0.025) if l>-1 else np.nan,diff_hi=np.nanquantile(d,0.975) if l>-1 else np.nan))
			#Calibration of the probabilities: expected / observed number of bleached surveys
			rows.append(dict(rule=vname[v],lead=l,stratum=k,metric="expected_over_observed",value=P[(v,l)][sel].sum()/yy.sum()))
Q=pd.DataFrame(rows)
Q.to_csv("model_outputs/logit_bleaching_scores.csv",index=False)
ktab.to_csv("model_outputs/logit_bleaching_threshold.csv",index=False)
#Reliability: observed frequency per bin of P (ecoregion-month variant, all surveys)
bins=np.array([0,0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.8,1.0])
rel=[]
for l in [0,1,4,7]:
	b=np.digitize(P[("em",l)],bins[1:-1])
	for i in range(len(bins)-1):
		m=b==i
		if m.sum()>=20:
			rel.append(dict(lead=l,bin=i,mean_P=P[("em",l)][m].mean(),obs_freq=y[m].mean(),n=int(m.sum())))
rel=pd.DataFrame(rel)
rel.to_csv("model_outputs/logit_bleaching_reliability.csv",index=False)
pd.set_option("display.width",250)
print(Q[Q.lead.isin([0,1,4,7])&Q.metric.isin(["freq_bias","hit_rate","false_alarm_ratio","sedi","roc","expected_over_observed"])&
	Q.stratum.isin(["All","El Nino"])].pivot_table(index=["stratum","metric","rule"],columns="lead",values="value").round(3).to_string())

#### Figure: rows all / El Nino; columns ROC, SEDI, hit rate, false alarm ratio, frequency bias, calibration ####
L=pd.read_csv("model_outputs/baseline_bleaching_scores.csv")
L=L[L.rule.isin(["Zero baseline, 50%","Zero baseline, tuned k","Ecoregion baseline, 50%","Zero baseline"])]
Q=pd.concat([Q,L.replace({"rule":{"Zero baseline":"Linear, zero baseline","Zero baseline, 50%":"Linear, zero baseline, 50%",
	"Zero baseline, tuned k":"Linear, zero baseline, tuned k","Ecoregion baseline, 50%":"Linear, ecoregion baseline, 50%"}})],ignore_index=True)
rcol={"Linear, zero baseline, 50%":"#6250d6","Linear, zero baseline, tuned k":"#eb6834","Linear, ecoregion baseline, 50%":"0.6",
	"Logit, ecoregion-month, P >= 0.5":"#1baf7a","Logit, ecoregion-month, tuned":"#e87ba4","Logit, own site, P >= 0.5":"#2a78d6"}
roc_col={"Linear, zero baseline":"#6250d6","Logit, ecoregion-month":"#1baf7a","Logit, own site":"#2a78d6"}
metrics=[("roc","ROC area",0.5),("sedi","SEDI",0),("hit_rate","Hit rate",None),("false_alarm_rate","False alarm rate",None),("false_alarm_ratio","False alarm ratio",None),
	("freq_bias","Frequency bias",1)]
fig,axs=plt.subplots(2,7,figsize=(WIDTH*7/6,4.4))
for r,st in enumerate(["All","El Nino"]):
	for j,(m,lab,ref) in enumerate(metrics):
		ax=axs[r,j]
		cols=roc_col if m=="roc" else rcol
		for i,rule in enumerate(cols):
			d=Q[(Q.rule==rule)&(Q.stratum==st)&(Q.metric==m)&(Q.lead>=0)].sort_values("lead")
			x=np.where(d.lead==0,-0.6,d.lead)+(i-(len(cols)-1)/2)*0.09
			ax.errorbar(x,d.value,yerr=[d.value-d.lo,d.hi-d.value],fmt="o-",color=cols[rule],ms=2,lw=0.9,elinewidth=0.5,label=rule)
			if m=="roc":
				c=Q[(Q.rule==rule)&(Q.stratum==st)&(Q.metric=="roc")&(Q.lead==-1)].value
				if len(c):
					ax.axhline(c.iloc[0],color=cols[rule],lw=0.7,ls="--",zorder=0)
		if ref is not None:
			ax.axhline(ref,color="0.6",lw=0.6,ls=":")
		ax.axvline(0.2,color="0.85",lw=0.6)
		ax.set_xticks([-0.6]+list(leads))
		ax.set_xticklabels(["Obs."]+[str(l) for l in leads])
		ax.set_xlabel("Forecast lead month")
		ax.set_ylabel(lab)
	axs[r,0].set_ylim(0.45,0.85)
	axs[r,1].set_ylim(-0.1,1)
	axs[r,2].set_ylim(0,1)
	axs[r,3].set_ylim(0,1)
	axs[r,4].set_ylim(0,1)
	axs[r,5].set_ylim(0,2)
	axs[r,0].text(-0.75,0.5,"All surveys" if st=="All" else "El Niño",transform=axs[r,0].transAxes,rotation=90,va="center",
		ha="center",fontsize=7,fontweight="bold")
#Calibration: reliability (all surveys) and expected / observed bleached surveys by lead
ax=axs[0,6]
lc={0:"k",1:"#2a78d6",4:"#eda100",7:"#e87ba4"}
for l in [0,1,4,7]:
	d=rel[rel.lead==l]
	ax.plot(d.mean_P,d.obs_freq,"o-",color=lc[l],ms=2,lw=0.9,label="Obs." if l==0 else "Lead " + str(l))
ax.plot([0,1],[0,1],color="0.6",lw=0.6,ls=":")
ax.set_xlim(0,1)
ax.set_ylim(0,1)
ax.set_xlabel("Forecast probability")
ax.set_ylabel("Observed frequency")
ax.legend(frameon=False,fontsize=5,loc="lower right",bbox_to_anchor=(1.06,-0.02),handlelength=0.8,handletextpad=0.3,labelspacing=0.25,markerscale=0)
ax=axs[1,6]
for k,c in [("All","k"),("El Nino","#eb6834"),("non-El Nino","#1baf7a")]:
	d=Q[(Q.rule=="Logit, ecoregion-month")&(Q.stratum==k)&(Q.metric=="expected_over_observed")&(Q.lead>=0)].sort_values("lead")
	ax.plot(np.where(d.lead==0,-0.6,d.lead),d.value,"o-",color=c,ms=2,lw=0.9,label={"All":"All","El Nino":"El Niño","non-El Nino":"Non-El Niño"}[k])
ax.axhline(1,color="0.6",lw=0.6,ls=":")
ax.axvline(0.2,color="0.85",lw=0.6)
ax.set_xticks([-0.6]+list(leads))
ax.set_xticklabels(["Obs."]+[str(l) for l in leads])
ax.set_xlabel("Forecast lead month")
ax.set_ylabel("Expected / observed bleached")
ax.set_ylim(0,2)
ax.legend(frameon=False,fontsize=5.5,loc="upper left")
for i,ax in enumerate(axs.ravel()):
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.tick_params(labelsize=5.5)
	ax.xaxis.label.set_size(6)
	ax.yaxis.label.set_size(6.5)
	ax.text(-0.02,1.04,"abcdefghijklmn"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h,l=axs[0,2].get_legend_handles_labels()
fig.legend(h,l,loc="upper center",ncol=3,frameon=False,fontsize=6.5)
fig.tight_layout(rect=(0.035,0,1,0.9),w_pad=0.4)
fig.savefig("figs/hindcast_validation/logit_bleaching.png",dpi=300)
print("Saved figs/hindcast_validation/logit_bleaching.png")
