import numpy as np
import pandas as pd
from skillplots import yesno_metrics

#Shared skill scores and significance tests of the hindcast validation (user 2026-12-06: the past-only and leave-out tests, DHW >= 4 and bleaching >= 10 /
#30% scored the same way; used by 76, 75, 106, 87).
#Scores of one stratum and lead: ROC area (continuous score), SEDI and hit rate / false alarm rate / false alarm ratio / frequency bias of two yes/no
#rules (P1 = 50% rule, P2 = k tuned to frequency bias 1), and the anomaly correlation (below). Every cell / survey counts equally.
#Climatological reference, like for like (user 2026-12-07): the 50% rule against the climatological probability with the 50% rule, the tuned k against the climatology with its own
#tuned k. A climatology (or forecast) that never predicts an event, e.g. the 50% climatology of bleaching >= 30%, has an undefined SEDI; it cannot discriminate, so its SEDI is
#set to 0 = no skill (user 2026-12-07), and every case is then tested the same way.
#Every score is tested (user 2026-12-07): anomaly correlation, ROC area, SEDI and hit rate one-sided higher, false alarm rate and false alarm ratio one-sided LOWER than the climatology with
#the same rule; frequency bias two-sided different from 1 (significant = biased, not skilful). Hit rate and false alarms are to be read together with SEDI and bias (each improves by simply
#calling more or fewer events). False alarm ratio where no event is ever predicted: undefined, set to that of a no-skill forecast = 1 - event frequency (as SEDI = 0).
#Testable strata (one rule for every score): at least MIN_YEARS = 5 years / seasons (two-sided: 6); with fewer, not even the most extreme of the 2^n swaps reaches 5% (significant = NaN).
#Significance of ROC and SEDI: paired year-swap permutation (DelSole & Tippett 2014): forecast and climatology exchanged in a random half of the years, whole
#years together (user 2026-12-06: not province-years, whose forecast gains are not independent within years); one-sided 5%. All 2^n swaps when that is at most
#NPERM (past-only: 9 years = 512, exact p), otherwise NPERM random swaps. Hit rate and false alarms: the same swaps. Frequency bias: the same swaps between the numbers of predicted and of
#observed events (null: exchangeable within years, so bias 1); their sum is fixed, so |predicted - observed| orders the swaps as |log bias| does.
NPERM=20000
ALPHA=0.05
MIN_YEARS=5

def sedi(h,fa,npos,nneg):
	return yesno_metrics(h,npos-h,fa,nneg-fa)["sedi"]
def sedi0(h,fa,npos,nneg):
	"""SEDI with 0 (no skill) for a forecast that never predicts an event."""
	return np.where(np.asarray(h)+np.asarray(fa)==0,0.0,sedi(h,fa,npos,nneg))
def swaps(ny,seed=13):
	"""Swap indicators (permutation, year) and whether they are the complete set."""
	if 2**ny<=NPERM:
		return ((np.arange(2**ny)[:,None]>>np.arange(ny))&1).astype(float),True
	return (np.random.default_rng(seed).random((NPERM,ny))<0.5).astype(float),False
def pvalue(null,obs,exact):
	ok=np.isfinite(null)
	if not np.isfinite(obs) or not ok.any():
		return np.nan
	c=(null[ok]>=obs-1e-12).sum()
	return c/ok.sum() if exact else (c+1)/(ok.sum()+1)
def test_sedi(yf,yc,pn,flips,exact):
	"""yf, yc (year, [hits, false alarms]) of forecast and climatology, pn (year, [events, non-events]) -> SEDI, climatology SEDI, p (0 where no event is ever predicted)."""
	P,N=pn.sum(0)
	tf,tc=yf.sum(0),yc.sum(0)
	vf,vc=float(sedi0(*tf,P,N)),float(sedi0(*tc,P,N))
	d=flips@(yc-yf)
	null=sedi0(tf[0]+d[:,0],tf[1]+d[:,1],P,N)-sedi0(tc[0]-d[:,0],tc[1]-d[:,1],P,N)
	return vf,vc,pvalue(null,vf-vc,exact)
def far0(h,fa,npos,nneg):
	"""False alarm ratio with 1 - event frequency (no skill) for a forecast that never predicts an event."""
	yes=np.asarray(h)+np.asarray(fa)
	return np.where(yes==0,nneg/(npos+nneg),np.asarray(fa)/np.where(yes==0,1,yes))
RATES={"hit_rate":(1,lambda h,fa,P,N:h/P),"false_alarm_rate":(-1,lambda h,fa,P,N:fa/N),"false_alarm_ratio":(-1,far0)}     #sign: +1 higher is better
def test_rate(metric,yf,yc,pn,flips,exact):
	"""Hit rate (higher) or false alarm rate / ratio (lower than the climatology), as test_sedi."""
	sg,f=RATES[metric]
	P,N=pn.sum(0)
	tf,tc=yf.sum(0),yc.sum(0)
	vf,vc=float(f(*tf,P,N)),float(f(*tc,P,N))
	d=flips@(yc-yf)
	null=f(tf[0]+d[:,0],tf[1]+d[:,1],P,N)-f(tc[0]-d[:,0],tc[1]-d[:,1],P,N)
	return vf,vc,pvalue(sg*null,sg*(vf-vc),exact)
def test_bias(yf,pn,flips,exact):
	"""Two-sided p of frequency bias = 1: predicted and observed numbers of events exchanged in whole years."""
	d=yf.sum(1)-pn[:,0]
	return pvalue(np.abs((1-2*flips)@d),abs(d.sum()),exact)
def _roc_test(W,npairs,flips,exact):
	"""W[a][b] (year of event, year of non-event): Mann-Whitney wins of events scored by source a over non-events scored by source b."""
	S=[1-flips,flips]
	U=lambda s0,s1:sum(np.einsum("pi,ij,pj->p",A,W[a][b],B,optimize=True) for a,A in enumerate((s0,s1)) for b,B in enumerate((s0,s1)))/npairs
	vf,vc=W[0][0].sum()/npairs,W[1][1].sum()/npairs
	return float(vf),float(vc),pvalue(U(S[0],S[1])-U(S[1],S[0]),vf-vc,exact)
def test_roc(sf,sc,y,yi,ny,flips,exact):
	"""Scores of forecast and climatology, events y, year index yi -> ROC area, climatology ROC area, p."""
	W=[[np.zeros((ny,ny)) for _ in range(2)] for _ in range(2)]
	pos=np.flatnonzero(y)
	for b,sb in enumerate((sf,sc)):
		for j in range(ny):
			neg=np.sort(sb[~y&(yi==j)])
			if not len(neg):
				continue
			for a,sa in enumerate((sf,sc)):
				w=0.5*(np.searchsorted(neg,sa[pos],"left")+np.searchsorted(neg,sa[pos],"right"))
				W[a][b][:,j]=np.bincount(yi[pos],weights=w,minlength=ny)
	return _roc_test(W,float(y.sum())*float((~y).sum()),flips,exact)
def test_roc_hist(hf,hc,flips,exact):
	"""As test_roc from histograms (year, score bin, [non-event, event])."""
	H=[h.astype(float) for h in (hf,hc)]
	below=[np.cumsum(h[...,0],-1)-0.5*h[...,0] for h in H]
	W=[[H[a][...,1]@below[b].T for b in range(2)] for a in range(2)]
	return _roc_test(W,H[0][...,1].sum()*H[0][...,0].sum(),flips,exact)
def contingency(yes,y,yi,ny):
	return np.stack([np.bincount(yi[yes&y],minlength=ny),np.bincount(yi[yes&~y],minlength=ny)],1).astype(float)
def score_rows(base,yf,yc,pn,roc,flips,exact):
	"""Long-format rows (metric, value, clim, p_value, significant) from the per-year counts {"P1": 50% rule, "P2": tuned k} of forecast and climatology;
	roc = (value, clim, p)."""
	sig=lambda ok,need=MIN_YEARS:bool(ok) if len(pn)>=need else np.nan
	rows=[dict(base,metric="roc",value=roc[0],clim=roc[1],p_value=roc[2],significant=sig(roc[2]<ALPHA))]
	P=pn[:,0].sum()
	for r in ("P1","P2"):
		v,c,p=test_sedi(yf[r],yc[r],pn,flips,exact)
		rows.append(dict(base,metric="sedi_" + r,value=v,clim=c,p_value=p,significant=sig(p<ALPHA and v>0)))
		for k in RATES:
			v,c,p=test_rate(k,yf[r],yc[r],pn,flips,exact)
			rows.append(dict(base,metric=k + "_" + r,value=v,clim=c,p_value=p,significant=sig(p<ALPHA)))
		p=test_bias(yf[r],pn,flips,exact)
		rows.append(dict(base,metric="freq_bias_" + r,value=yf[r].sum()/P,clim=yc[r].sum()/P,p_value=p,significant=sig(p<ALPHA,MIN_YEARS+1)))
	return rows
def survey_scores(y,years,strata,F,C,**base):
	"""Bleaching at the validation surveys: F {lead: (score, yes 50% rule, yes tuned k)}, C (score, yes 50% rule, yes tuned k) of the climatology, strata {name: mask}."""
	rows=[]
	for st,m in strata.items():
		if not y[m].any() or y[m].all():
			continue
		uy,yi=np.unique(years[m],return_inverse=True)
		flips,exact=swaps(len(uy))
		pn=np.stack([np.bincount(yi,weights=y[m],minlength=len(uy)),np.bincount(yi,weights=~y[m],minlength=len(uy))],1)
		ct=lambda a,b:{"P1":contingency(a[m],y[m],yi,len(uy)),"P2":contingency(b[m],y[m],yi,len(uy))}
		yc=ct(C[1],C[2])
		for l,(s,y1,y2) in F.items():
			ok=np.isfinite(s[m])
			assert ok.all(),"missing forecasts at lead " + str(l)
			rows+=score_rows(dict(base,stratum=st,lead=l,n=int(m.sum()),n_events=int(y[m].sum()),n_years=len(uy),
				eff_years=pn[:,0].sum()**2/(pn[:,0]**2).sum()),ct(y1,y2),yc,pn,
				test_roc(s[m],C[0][m],y[m],yi,len(uy),flips,exact),flips,exact)
	return rows

def k_tuned(p,y,group,train_of,kgrid=np.round(np.arange(0.01,1.0001,0.01),2)):
	"""k per survey: tuned per group (coral reef province) to frequency bias 1 on the surveys train_of(year) of that group; train_of = {year: mask}."""
	k=np.full(len(p),0.5)
	for g in np.unique(group):
		for Y,(te,tr) in train_of.items():
			a,b=te&(group==g),tr&(group==g)
			if a.any() and y[b].sum()>0:
				k[a]=kgrid[np.argmin(np.abs((p[b][:,None]>=kgrid[None]).sum(0)/y[b].sum()-1))]
	return k
def loyo_masks(years):
	return {Y:(years==Y,years!=Y) for Y in np.unique(years)}

#### Bleaching anomaly correlation (timing; as 75 since 2026-11-01) ####
#Region-season means of observed and predicted heat-driven bleaching over the SAME surveys: surveys -> site-seasons, minus each site's mean over the evaluated
#seasons (sites with >= 2 seasons), averaged per province-season (>= 10 surveys), province means removed; correlation pooled over the province-seasons.
#Strata: El Nino = province-seasons with most surveys in the El Nino windows. Null: the seasons of the predicted series permuted, the SAME permutation
#for all provinces (whole seasons together, as the year swaps: provinces share the forecast run and the El Nino; pairs without a donor season dropped). Independent of any rule,
#so one value for both rules; reference zero.
def timing_rows(region,season,site,el,obs,pred,nperm=5000,**base):
	"""pred {lead: predicted bleaching}; returns rows metric anom_corr and the province-season series."""
	D=pd.DataFrame(dict(region=region,season=season,site=site,el=np.asarray(el,float),obs=obs,**{"s_" + str(l):v for l,v in pred.items()}))
	while len(D):
		keep=(D.groupby(["region","season"]).obs.transform("size")>=10)&(D.groupby("site").season.transform("nunique")>=2)
		if keep.all():
			break
		D=D[keep]
	V=["obs"]+["s_" + str(l) for l in pred]
	SS=D.groupby(["region","site","season"])[V].mean()
	SS=SS-SS.groupby(level="site").transform("mean")
	RS=SS.groupby(level=["region","season"]).mean()
	RS["el_frac"]=D.groupby(["region","season"]).el.mean().reindex(RS.index)
	RS=RS.reset_index()
	A=RS[V]-RS.groupby("region")[V].transform("mean")
	rng=np.random.default_rng(15)
	rows=[]
	for st,m in {"All":np.ones(len(RS),bool),"El Nino":(RS.el_frac>=0.5).values,"non-El Nino":(RS.el_frac<0.5).values}.items():
		if m.sum()<4:
			continue
		ur,ri=np.unique(RS.region.values[m],return_inverse=True)
		us,si=np.unique(RS.season.values[m],return_inverse=True)
		perms=np.argsort(rng.random((nperm,len(us))),1)
		def grid(v):
			g=np.full((len(ur),len(us)),np.nan)
			g[ri,si]=v
			return g
		O=grid(A.obs.values[m])
		def corr(F):
			ok=np.isfinite(F)&np.isfinite(O)
			return np.corrcoef(F[ok],O[ok])[0,1] if ok.sum()>3 else np.nan
		for l in pred:
			F=grid(A["s_" + str(l)].values[m])
			v=float(corr(F))
			p=pvalue(np.array([corr(F[:,q]) for q in perms]),v,False)
			rows.append(dict(base,stratum=st,lead=l,metric="anom_corr",value=v,clim=0.0,p_value=p,significant=bool(p<ALPHA) if len(us)>=MIN_YEARS else np.nan,
				n_seasons=int(m.sum()),n_years=len(us)))
	return rows,RS
