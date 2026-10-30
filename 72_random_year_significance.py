import sys
import numpy as np
import pandas as pd
from skillplots import leads,yesno_metrics,bleach_regions
from impact import Impact,threshold_arg

#Main significance test of the bleaching forecast skill (test B, user 2026-10-30): skill vs 1000 random-year forecasts.
#A random-year forecast gives every survey the forecast for its own location, calendar month and lead from a randomly
#drawn hindcast year (1986-2025, all years, so El Nino years in their natural frequency; one permutation of the years per
#random forecast, shared by all surveys, so years move together); lead 0: the observed DHW of the random year. The
#random-year DHW (71) goes through exactly the realisations of 47 (members, parameter draws, leave-one-year-out
#parameters of the survey's own year) to give the probability p and the continuous score (mean heat-driven bleaching).
#Unlike the year shuffle of 56 (test A, donors only from survey years at other sites, tilted towards bleaching years by
#survey effort), the system gets credit for predicting the year's conditions, El Nino included. Scores and strata as 56:
#ROC area (continuous score), Brier skill score (p vs the LOYO base rate), SEDI of the 50% rule and the regionally tuned k;
#significant = above the 97.5th percentile of the random forecasts (BSS, SEDI also > 0, applied in the figures).
#Inputs: 47's survey_prob.parquet, 41's k, data/bleach_validation/survey_dhw_allyears.npz (71, copied from the HPC).
#Staged tests (user 2026-10-30; argument "staged"), in the spirit of Jacox et al. 2022 (random forecasts from the OBSERVED
#series at the same location): random-year forecasts from the observed DHW (71, lead-independent) of a random year
#1986-2025 at the survey's location and calendar month,
# exposure (B-obs): with the true regional impact model -> random_year_obs_significance.csv
# full system: with a random impact model per region (one of the six regional models with a bleaching response, drawn with
#   replacement per region and random forecast, probability proportional to each model's number of fitted surveys; all
#   surveys of a region share it) -> random_year_full_significance.csv; uniform draws -> random_year_full_uniform_*
#Beating "exposure" shows the DHW forecast (timing and magnitude of exposure) adds skill; beating "full system" shows the
#forecast system (exposure + regional sensitivity) beats random exposure and random sensitivity.
#Output: model_outputs/<spec>/[t<N>/]random_year[_obs|_full]_significance.csv.
#Usage: python 72_random_year_significance.py <spec> [t<N>] [staged]

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
STAGED="staged" in sys.argv[2:]
THR,TSUB=threshold_arg(sys.argv[2:])
OUT="model_outputs/" + SPEC + "/" + TSUB
NSH=1000
N_REAL=1000
rng=np.random.default_rng(11)
P=pd.read_parquet(OUT + "survey_prob.parquet")
S=pd.read_csv("data/bleach_validation/surveys_v2.csv",low_memory=False).set_index("survey").loc[P.survey]
n=len(P)
y=P.y.values.astype(bool)
yr=P.Date_Year.values
reg=P.region.values
L=[0]+list(leads)

#Realisations as 47 (same random stream: rng(1), the coracle_v1 draws first, then the spec's parameter draws)
rng_b=np.random.default_rng(1)
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
rng_b.multivariate_normal(np.zeros(2),vcov,size=N_REAL)
IM=Impact(SPEC)
models=IM.model_of(S.coord_id.values)
eps_m=IM.draws(N_REAL,rng_b)
member_idx=np.arange(N_REAL)%25

Z=np.load("data/bleach_validation/survey_dhw_allyears.npz")
years=Z["years"]
pidx={(int(c),int(m)):i for i,(c,m) in enumerate(Z["pairs"])}
pi=np.array([pidx[(int(c),int(m))] for c,m in zip(S.coord_id,S.Date_Month)])
ny=len(years)
if not STAGED:
	#p and score for every survey, donor year and lead
	pY=np.full((len(L),n,ny),np.nan,dtype=np.float32)
	sY=np.full((len(L),n,ny),np.nan,dtype=np.float32)
	for j in range(ny):
		for a,l in enumerate(L):
			dhw=Z["obs"][pi,j][:,None] if l==0 else Z["fc"][pi,j,l-1][:,member_idx]
			ok=np.isfinite(dhw).all(1)
			B=np.full((n,N_REAL),np.nan)
			B[ok]=IM.bleach(np.broadcast_to(dhw[ok],(ok.sum(),N_REAL)),models[ok],years=yr[ok],
				eps=eps_m)
			pY[a,:,j]=np.where(ok,(B>=THR).mean(1),np.nan)
			sY[a,:,j]=np.where(ok,B.mean(1),np.nan)
		print("year",years[j],"done",flush=True)

	#Check: the own-year values reproduce 47 (surveys of 1986-2025)
	own=np.searchsorted(years,yr)
	inr=(yr>=years[0])&(yr<=years[-1])
	for a,l in enumerate(L):
		d=np.nanmax(np.abs(pY[a,inr,own[inr]]-P["p_" + str(l)].values[inr]))
		print("lead",l,": max |p(own year) - p(47)| =",round(float(d),3))
else:
	#Observed-DHW random-year forecasts for every regional model (lead-independent): p and score per model, survey, year
	from skillplots import bleach_regions as RM
	pM=np.full((len(RM),n,ny),np.nan,dtype=np.float32)
	sM=np.full((len(RM),n,ny),np.nan,dtype=np.float32)
	for j in range(ny):
		dhw=Z["obs"][pi,j][:,None]
		ok=np.isfinite(dhw[:,0])
		for a,mname in enumerate(RM):
			B=np.full((n,N_REAL),np.nan)
			B[ok]=IM.bleach(np.broadcast_to(dhw[ok],(ok.sum(),N_REAL)),np.full(ok.sum(),mname,dtype=object),years=yr[ok],eps=eps_m)
			pM[a,:,j]=np.where(ok,(B>=THR).mean(1),np.nan)
			sM[a,:,j]=np.where(ok,B.mean(1),np.nan)
		print("year",years[j],"done",flush=True)
	true_m=np.array([RM.index(m) for m in models])
	own=np.searchsorted(years,yr)
	inr=(yr>=years[0])&(yr<=years[-1])
	d=np.nanmax(np.abs(pM[true_m[inr],np.flatnonzero(inr),own[inr]]-P["p_0"].values[inr]))
	print("lead 0 check: max |p(own year, true model) - p(47)| =",round(float(d),3))

#Yes/no rules and strata as 56
K=pd.read_csv(OUT + "bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
kreg={l:K.reindex(list(zip(reg,np.full(n,l),yr))).values for l in L}
strata={"All":np.ones(n,bool),"El Nino":P.elnino.values,"non-El Nino":~P.elnino.values}
strata.update({r:reg==r for r in bleach_regions})
strata.update({r + "|El Nino":(reg==r)&P.elnino.values for r in bleach_regions})
uyears,year_idx=np.unique(yr,return_inverse=True)
base={}
for s,m in strata.items():
	cnt=np.bincount(year_idx[m],minlength=len(uyears)).astype(float)
	ev=np.bincount(year_idx[m],weights=y[m],minlength=len(uyears))
	b=np.full(n,np.nan)
	b[m]=((ev.sum()-ev)/(cnt.sum()-cnt))[year_idx[m]]
	base[s]=b
def auc(score,yy):
	ok=np.isfinite(score)
	score,yy=score[ok],yy[ok]
	u,inv=np.unique(score,return_inverse=True)
	pp=np.bincount(inv,weights=yy,minlength=len(u))
	nn=np.bincount(inv,weights=~yy,minlength=len(u))
	return (pp*(np.cumsum(nn)-nn+0.5*nn)).sum()/(pp.sum()*nn.sum())
def scores(pl,sl):
	out={}
	for s,m in strata.items():
		if not m.any():
			continue
		yy=y[m]
		for a,l in enumerate(L):
			pp,ss=pl[a][m],sl[a][m]
			ok=np.isfinite(pp)
			out[(s,l,"roc")]=auc(ss,yy)
			out[(s,l,"bss")]=1-np.mean((yy[ok]-pp[ok])**2)/np.mean((yy[ok]-base[s][m][ok])**2)
			for prod,f in [("P1",pp>=0.5),("P2",pp>=kreg[l][m])]:
				f=f&ok
				out[(s,l,"sedi_" + prod)]=float(yesno_metrics((f&yy).sum(),(~f&yy&ok).sum(),(f&~yy).sum(),(~f&~yy&ok).sum())["sedi"])
	return out
obs=scores([P["p_" + str(l)].values for l in L],[P["s_" + str(l)].values for l in L])
yi=np.searchsorted(years,yr)
outside=~inr
def year_draw():
	j=rng.permutation(ny)[np.clip(yi,0,ny-1)]
	j[outside]=rng.integers(0,ny,outside.sum())   #survey years outside 1986-2025: a random year each
	return j
def run_null(draw):
	null={k:[] for k in obs}
	for b in range(NSH):
		pl,sl=draw()
		sh=scores(pl,sl)
		for k,v in sh.items():
			null[k].append(v)
		if b%100==0:
			print("random forecast",b,flush=True)
	return null
def save(null,name):
	rows=[]
	for k,v in obs.items():
		nv=np.array(null[k])
		q=np.nanquantile(nv,0.975)
		rows.append(dict(stratum=k[0],lead=k[1],metric=k[2],value=v,null_median=np.nanmedian(nv),null_p975=q,
			p_value=(np.sum(nv>=v)+1)/(np.isfinite(nv).sum()+1),significant=bool(v>q)))
	R=pd.DataFrame(rows)
	R.to_csv(OUT + name,index=False)
	print(name)
	print(R[(R.metric=="roc")&R.lead.isin([1,4,7])].pivot_table(index="stratum",columns="lead",values=["value","null_p975"]).round(3).to_string())
idx=np.arange(n)
if not STAGED:
	def draw():
		j=year_draw()
		return [pY[a,idx,j] for a in range(len(L))],[sY[a,idx,j] for a in range(len(L))]
	save(run_null(draw),"random_year_significance.csv")
else:
	ureg=np.unique(reg)
	def draw_obs():
		j=year_draw()
		p0,s0=pM[true_m,idx,j],sM[true_m,idx,j]
		return [p0]*len(L),[s0]*len(L)
	#Random impact model per region: drawn with probability proportional to the number of fitted surveys of each regional
	#model (main: the sensitivity of a randomly chosen surveyed reef) or uniformly over the six models (sensitivity check)
	nfit=pd.read_csv("model_outputs/" + SPEC + "/params.csv").query("held_out=='full'").set_index("model").n_used
	w=np.array([nfit[m] for m in RM],float)
	w/=w.sum()
	print("Model weights:",dict(zip(RM,w.round(3))))
	def make_full(prob):
		def draw_full():
			j=year_draw()
			rm=dict(zip(ureg,rng.choice(len(RM),len(ureg),p=prob)))
			m=np.array([rm[r] for r in reg])
			p0,s0=pM[m,idx,j],sM[m,idx,j]
			return [p0]*len(L),[s0]*len(L)
		return draw_full
	save(run_null(draw_obs),"random_year_obs_significance.csv")
	save(run_null(make_full(w)),"random_year_full_significance.csv")
	save(run_null(make_full(np.full(len(RM),1/len(RM)))),"random_year_full_uniform_significance.csv")
