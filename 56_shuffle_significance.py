import os
import sys
import numpy as np
import pandas as pd
from skillplots import leads,yesno_metrics

#Significance of the bleaching forecast skill against random forecasts (user decision 2026-10-29; following Jacox et al.
#2022, Nature 604, 486: skill significant where it exceeds the 97.5th percentile of the skill of random forecasts that
#keep the dependence structure of the data). Random forecasts: the survey years are shuffled within each forecast region,
#and every survey of year t receives the forecast of a survey of the donor year in the same region and calendar month
#(fallback: same region, any month of the donor year; then same region, any other year). Whole years move together, so
#the shared within-year signal is kept and only the year-specific information is broken. Observations are unchanged.
#Scores (leave-one-year-out forecasts of 47 <spec>, zero baseline): ROC area and Brier skill score (vs the LOYO base rate,
#as 47) of the realisation fraction p; SEDI of the 50% rule (p >= 0.5) and of the regionally tuned k (41 <spec>,
#k per tuning group, lead and held-out year). Strata as 54: all / El Nino / non-El Nino surveys and GBR, Caribbean,
#Coral Triangle (S + NE), other regions. 1000 shuffles.
#Output: model_outputs/<spec>/shuffle_significance.csv (stratum, lead, metric, value, null_p975, p_value, significant).
#Usage: python 56_shuffle_significance.py <spec> [t20] (after 41 and 47 <spec> [t20]; t20: bleaching >= 20%).

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
from impact import threshold_arg
OUT="model_outputs/" + SPEC + "/" + threshold_arg(sys.argv[2:])[1]
NSH=1000
rng=np.random.default_rng(7)
P=pd.read_parquet(OUT + "survey_prob.parquet")
n=len(P)
y=P.y.values.astype(bool)
yr=P.Date_Year.values
mo=P.Date_Month.values
reg=P.region.fillna("Other").values
L=[0]+list(leads)
p={l:P["p_" + str(l)].values for l in L}
#ROC on the continuous score of 47 (mean predicted heat-driven bleaching; user 2026-10-30), p for BSS and yes/no
sc={l:P["s_" + str(l)].values for l in L}

#Regionally tuned yes/no (41): k per tuning group, lead, held-out year
K=pd.read_csv(OUT + "bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
tgroup=reg   #k per impact region (41, user 2026-10-30)
yes={("P1",l):p[l]>=0.5 for l in L}
for l in L:
	k=K.reindex(list(zip(tgroup,np.full(n,l),yr))).values
	yes[("P2",l)]=p[l]>=k

#Strata and LOYO base rates (as 47)
from skillplots import bleach_regions as _r
strata={"All":np.ones(n,bool),"El Nino":P.elnino.values,"non-El Nino":~P.elnino.values}
strata.update({r:reg==r for r in _r})
strata.update({r + "|El Nino":(reg==r)&P.elnino.values for r in _r})   #user 2026-10-30
uyears,year_idx=np.unique(yr,return_inverse=True)
base={}
for s,m in strata.items():
	cnt=np.bincount(year_idx[m],minlength=len(uyears)).astype(float)
	ev=np.bincount(year_idx[m],weights=y[m],minlength=len(uyears))
	b=np.full(n,np.nan)
	b[m]=((ev.sum()-ev)/(cnt.sum()-cnt))[year_idx[m]]
	base[s]=b

def auc(score,yy):
	u,inv=np.unique(score,return_inverse=True)
	pp=np.bincount(inv,weights=yy,minlength=len(u))
	nn=np.bincount(inv,weights=~yy,minlength=len(u))
	return (pp*(np.cumsum(nn)-nn+0.5*nn)).sum()/(pp.sum()*nn.sum())
def scores(idx):
	"""Scores with forecasts taken from surveys idx (identity = actual forecasts)."""
	out={}
	for s,m in strata.items():
		yy=y[m]
		for l in L:
			pl=p[l][idx][m]
			out[(s,l,"roc")]=auc(sc[l][idx][m],yy)
			out[(s,l,"bss")]=1-np.mean((yy-pl)**2)/np.mean((yy-base[s][m])**2)
			for prod in ["P1","P2"]:
				f=yes[(prod,l)][idx][m]
				out[(s,l,"sedi_" + prod)]=float(yesno_metrics((f&yy).sum(),(~f&yy).sum(),(f&~yy).sum(),(~f&~yy).sum())["sedi"])
	return out

#Donor pools: surveys per (region, year, month) and (region, year)
cells={}
for i,(r,t,m) in enumerate(zip(reg,yr,mo)):
	cells.setdefault((r,t,m),[]).append(i)
	cells.setdefault((r,t),[]).append(i)
cells={k:np.array(v) for k,v in cells.items()}
ryears={r:np.unique(yr[reg==r]) for r in np.unique(reg)}
def shuffle_idx():
	idx=np.empty(n,int)
	for r,ys in ryears.items():
		d=dict(zip(ys,rng.permutation(ys)))
		for t in ys:
			own=cells[(r,t)]
			dy=d[t]
			for i in own:
				c=cells.get((r,dy,mo[i]))
				if c is None:
					c=cells[(r,dy)]
				idx[i]=c[rng.integers(len(c))]
	return idx

obs=scores(np.arange(n))
null={k:[] for k in obs}
for b in range(NSH):
	sh=scores(shuffle_idx())
	for k,v in sh.items():
		null[k].append(v)
	if b%100==0:
		print("shuffle",b,flush=True)
rows=[]
for k,v in obs.items():
	nv=np.array(null[k])
	q=np.nanquantile(nv,0.975)
	rows.append(dict(stratum=k[0],lead=k[1],metric=k[2],value=v,null_median=np.nanmedian(nv),null_p975=q,
		p_value=(np.sum(nv>=v)+1)/(np.isfinite(nv).sum()+1),significant=bool(v>q)))
R=pd.DataFrame(rows)
R.to_csv(OUT + "shuffle_significance.csv",index=False)
print(R[R.lead.isin([0,1,4,7])].pivot_table(index=["stratum","metric"],columns="lead",values="significant").astype(int).to_string())
print(R[(R.stratum=="All")&R.lead.isin([0,1,4,7])].pivot_table(index="metric",columns="lead",values=["value","null_p975"]).round(3).to_string())
