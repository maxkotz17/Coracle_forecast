import sys
import numpy as np
import pandas as pd
from skillplots import leads,bleach_regions
from impact import threshold_arg

#Alternative significance test (test C, user 2026-10-30): is the forecast's ROC area higher than that of the climatological
#reference? Paired permutation test on the difference ROC(forecast) - ROC(climatology): both rank the surveys by the same
#continuous score (mean predicted heat-driven bleaching over the realisations of 47; climatology = unconditional
#site x calendar-month mean observed DHW 1985-2024, all years), so under the null of no difference the two scores of a
#survey are exchangeable. Each of 1000 permutations swaps forecast and climatological scores in a random half of the
#survey years (whole years together, shared by all strata; in the spirit of DelSole & Tippett 2014). Significant = the
#observed difference exceeds the 97.5th percentile of the permuted differences. Captures region and season like the
#random-year test (72) but gives no credit for predicting El Nino conditions.
#Input: 47's survey_prob.parquet. Output: model_outputs/<spec>/[t<N>/]climatology_permutation.csv.
#Usage: python 73_climatology_permutation.py <spec> [t<N>]

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
THR,TSUB=threshold_arg(sys.argv[2:])
OUT="model_outputs/" + SPEC + "/" + TSUB
NSH=1000
rng=np.random.default_rng(12)
P=pd.read_parquet(OUT + "survey_prob.parquet")
n=len(P)
y=P.y.values.astype(bool)
yr=P.Date_Year.values
reg=P.region.values
L=[0]+list(leads)
clim=P.clim_score.values
strata={"All":np.ones(n,bool),"El Nino":P.elnino.values,"non-El Nino":~P.elnino.values}
strata.update({r:reg==r for r in bleach_regions})
strata.update({r + "|El Nino":(reg==r)&P.elnino.values for r in bleach_regions})
uyears,year_idx=np.unique(yr,return_inverse=True)
def auc(score,yy):
	u,inv=np.unique(score,return_inverse=True)
	pp=np.bincount(inv,weights=yy,minlength=len(u))
	nn=np.bincount(inv,weights=~yy,minlength=len(u))
	return (pp*(np.cumsum(nn)-nn+0.5*nn)).sum()/(pp.sum()*nn.sum())
rows=[]
flips=rng.random((NSH,len(uyears)))<0.5
for l in L:
	f=P["s_" + str(l)].values
	for s,m in strata.items():
		if not m.any() or y[m].all() or not y[m].any():
			continue
		yy=y[m]
		d=auc(f[m],yy)-auc(clim[m],yy)
		nd=np.empty(NSH)
		for b in range(NSH):
			sw=flips[b][year_idx[m]]
			a=np.where(sw,clim[m],f[m])
			c=np.where(sw,f[m],clim[m])
			nd[b]=auc(a,yy)-auc(c,yy)
		q=np.quantile(nd,0.975)
		rows.append(dict(stratum=s,lead=l,metric="roc_minus_clim",value=d,null_median=np.median(nd),null_p975=q,
			p_value=(np.sum(nd>=d)+1)/(NSH+1),significant=bool(d>q)))
	print("lead",l,"done",flush=True)
R=pd.DataFrame(rows)
R.to_csv(OUT + "climatology_permutation.csv",index=False)
print(R[R.lead.isin([1,4,7])].pivot_table(index="stratum",columns="lead",values=["value","significant"]).round(3).to_string())
