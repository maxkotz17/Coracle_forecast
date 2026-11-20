import sys
import glob
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *
from skillplots import yesno_metrics

#DHW >= 4 forecast skill against the climatological reference (user 2026-11-01; replaces the year shuffle of 58 as the
#main significance test, as 75 for bleaching). Climatology = flat leave-one-year-out frequency of observed DHW >= 4 per
#cell and calendar month (all years with observations except the target year; standard WMO-style reference).
#Cell-level scores over all reef cells (as 32/40/47/58), all / El Nino / non-El Nino target months (windows as 24),
#target months up to HINDCAST_END, forecast probability = members 0-24 >= 4 / 25 (57's counts): ROC area, Brier
#skill score (vs the LOYO climatology), SEDI of the 50% rule (forecast >= 13 of 25 members; climatology p >= 0.5), each
#for the forecast and the climatology on the same cell-months.
#Significance: paired year-swap permutation (as 73/75): 1000 permutations swap forecast and climatological probabilities
#in a random half of the target years (all months and cells of a year together); significant = forecast-minus-climatology
#difference (BSS: the BSS) above the 95th percentile of the permuted differences. 95% intervals by resampling years.
#Probabilities are binned to 1/1000 (forecast k/25 exact) so that both share one histogram axis.
#Added (user 2026-11-01, Figure 1 b, d): sedi_k = SEDI of the tuned rule (p >= k, k tuned per region and lead to
#frequency bias 1 on the other years, as 41 for bleaching; climatology k tuned the same way); sedi_within = SEDI within
#region-months (in every region x target month the observed number of cells with DHW >= 4 is called yes from the top of
#the probability, ties sharing the remaining calls: only WHICH cells is scored; contingency pooled over region-months with
#both outcomes); sedi_within_month = the same within target months over all provinces (2026-11-03). Strata all / El Nino / non-El Nino and each region (all months); max_year_share = largest share of a
#single year in the events (calibration check of the per-region tests). Hit rate, false alarm rate / ratio and frequency
#bias of both rules (metric_P1: 50%, _P2: tuned k; forecast and climatology, no test) for the SI figure 78.
#By initialisation month (user 2026-11-09, SI figure 96): argument initmonth -> the same scores (ROC, SEDI of the 50% rule
#and of the tuned k, H / F / false alarm ratio / bias of both rules) per TARGET calendar month (strata tm01-tm12, all years;
#96 maps init month = target month - lead + 1), k still tuned per region and lead over all months; nothing else is
#computed -> skill/dhw_vs_clim_tm.csv (~5 min)
#Usage: python 76_dhw_vs_climatology.py [nosite|unitsonly|initmonth] [t8] (nosite: skip the within-cell timing test, ~30 min; unitsonly:
#only skill/dhw_unit_counts.npz for 82)
#Inputs: 57's cell counts (OUT_DIR/skill/cell_counts/), 22's observed DHW. Output: OUT_DIR/skill/dhw_vs_clim.csv
#(copy to data/skill/), skill/dhw_within_site_sedi.csv. HPC: 4 CPUs (memory), ~40 min.
#Threshold (user 2026-11-05, SI figure 94): DHW >= 4 by default; argument t8 -> DHW >= 8 (57's cell_counts8), outputs with suffix _t8
THR=8 if "t8" in sys.argv[1:] else 4
#DHW product (user 2026-11-20): fit=l5yo -> leave-5-years-out bias adjustment (57 fit=l5yo cell counts), outputs in OUT_DIR/skill/l5yo/;
#k still tuned leave-one-year-out and the climatology leave-one-year-out, as for the main product
SK=OUT_DIR + "skill/" + skill_sub(fit_arg(sys.argv[1:]))
os.makedirs(SK,exist_ok=True)
TSX="" if THR==4 else "_t" + str(THR)
NPERM=1000
QQ=0.95     #one-sided test at 5% (user 2026-11-01; was the 97.5th percentile)
NBOOT=500
NB=1001
rng=np.random.default_rng(14)
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc")[["obs"]] for p in range(1,9)],dim="coord_id")
ids=O.coord_id.values
PM=pd.read_csv("data/pixel_map.csv",usecols=["coord_id","region"]).drop_duplicates("coord_id").set_index("coord_id").region
rnames,rcode=np.unique(PM.reindex(ids).fillna("none").values,return_inverse=True)
inprov=np.isin(rnames[rcode],FORECAST_PROVINCES)     #forecast coral reef provinces only (user 2026-11-03)
R_=len(rnames)
months=pd.DatetimeIndex(O.month.values).to_period("M")
years=np.arange(1985,HINDCAST_END.year+1)
Ny,nc=len(years),len(ids)
ob=np.full((Ny,12,nc),-1,np.int8)
for i,m in enumerate(months):
	if m.year in years and m<=HINDCAST_END:
		v=O.obs.isel(month=i).values
		ob[m.year-years[0],m.month-1]=np.where(np.isfinite(v)&inprov,(v>=THR).astype(np.int8),-1)
#LOYO climatological probability per (year, calendar month, cell), binned to 1/1000
ev=(ob==1).sum(0)
nv=(ob>=0).sum(0)
with np.errstate(invalid="ignore",divide="ignore"):
	pc=(ev[None]-(ob==1))/(nv[None]-(ob>=0))
ckey=np.where(np.isfinite(pc),np.rint(pc*1000),-1).astype(np.int16)
del pc
C=np.full((7,Ny,12,nc),255,np.uint8)
for f in sorted(glob.glob(SK + "cell_counts/cell_counts" + str(THR) + "_*.npz")):
	z=np.load(f)
	assert (z["coord_id"]==ids).all()
	for init,c in zip(z["inits"],z["counts"]):
		init=pd.Period(init,"M")
		for l in range(7):
			t=init+l
			if t.year in years and t<=HINDCAST_END:
				C[l,t.year-years[0],t.month-1]=c[l]
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
tm=pd.period_range(str(years[0]) + "-01",str(years[-1]) + "-12",freq="M").values.reshape(Ny,12)
eln=np.array([[any(pd.Period(a,"M")<=t<=pd.Period(b,"M") for a,b in windows) for t in row] for row in tm])
strata={"All":np.ones((Ny,12),bool),"El Nino":eln,"non-El Nino":~eln}
INITMONTH="initmonth" in sys.argv[1:]
if INITMONTH:
	strata={"tm%02d" % (m+1):np.tile(np.arange(12)==m,(Ny,1)) for m in range(12)}

#Histograms (year, stratum, probability bin x observed) for forecast and climatology on the same valid cell-months
mkey=(np.arange(12,dtype=np.int64).reshape(12,1)*R_+rcode[None].astype(np.int64))*NB*2
def year_hist(key,valid,obs):
	h=np.bincount((mkey+key.astype(np.int64)*2+obs)[valid],minlength=12*R_*NB*2).reshape(12,R_,NB,2)
	return h
def rcum(h,ax=-2):
	"""Reverse cumulative sum over the probability bins (count at or above each bin)."""
	return np.flip(np.cumsum(np.flip(h,ax),ax),ax)
def tuned_counts(h):
	"""h (year, month, region, bin, obs) -> hits and false alarms per (year, month, region) of p >= k, k tuned per region
	on the other years to frequency bias 1."""
	T=h.sum(1)
	tr=T.sum(0)[None]-T
	yes=rcum(tr.sum(-1,keepdims=True))[...,0]
	bias=yes/np.maximum(tr[...,1].sum(-1,keepdims=True),1)
	b=np.argmin(np.abs(bias-1),-1)                       #(year, region)
	cs=rcum(h)
	ix=np.broadcast_to(b[:,None,:,None,None],h.shape[:3]+(1,2))
	return np.take_along_axis(cs,ix,3)[...,0,:]
def within_counts(h):
	"""h (year, month, region, bin, obs) -> hits and false alarms per (year, month, region) when the observed number of
	events is called yes from the top of p (ties share the remaining calls)."""
	tot=h.sum(-1)
	above=rcum(tot,-1)-tot
	npos=h[...,1].sum(-1,keepdims=True)
	with np.errstate(divide="ignore",invalid="ignore"):
		w=np.where(tot>0,np.clip((npos-above)/tot,0,1),0)
	return (w[...,None]*h).sum(-2)
HF,HC,CNT={},{},{}
for l in range(7):
	hf=np.zeros((Ny,12,R_,NB,2),np.int64)
	hc=np.zeros((Ny,12,R_,NB,2),np.int64)
	for yi in range(Ny):
		c=C[l,yi]
		valid=(c!=255)&(ob[yi]>=0)&(ckey[yi]>=0)
		hf[yi]=year_hist(c.astype(np.int64)*40,valid,ob[yi])
		hc[yi]=year_hist(ckey[yi],valid,ob[yi])
	for s,m in strata.items():
		HF[(l,s)]=np.einsum("ym,ymrbo->ybo",m.astype(np.int64),hf)
		HC[(l,s)]=np.einsum("ym,ymrbo->ybo",m.astype(np.int64),hc)
	PN=hf.sum(-2).astype(float)                               #(year, month, region, obs): events and non-events
	#counts (hits, false alarms): the obs axis is (non-event, event), so reversed
	CNT[l]=dict(sedi_k=(tuned_counts(hf)[...,::-1],tuned_counts(hc)[...,::-1],PN,np.ones(PN.shape[:3],bool)))
	if INITMONTH:
		print("lead",l+1,"histograms",flush=True)
		continue
	CNT[l]["sedi_within"]=(within_counts(hf)[...,::-1],within_counts(hc)[...,::-1],PN,(PN[...,0]>0)&(PN[...,1]>0))
	#Within target months over all provinces (user 2026-11-03: which cells anywhere, including which provinces): one group
	#per month, stored in province slot 0 (zeros elsewhere), evaluated for the all / El Nino / non-El Nino strata only
	pad=lambda a:np.concatenate([a,np.zeros(a.shape[:2]+(R_-1,)+a.shape[3:],a.dtype)],2)
	PNm=pad(PN.sum(2,keepdims=True))
	CNT[l]["sedi_within_month"]=(pad(within_counts(hf.sum(2,keepdims=True))[...,::-1]),pad(within_counts(hc.sum(2,keepdims=True))[...,::-1]),
		PNm,(PNm[...,0]>0)&(PNm[...,1]>0))
	print("lead",l+1,"histograms",flush=True)
#Per (lead, year, province) counts of the tuned rule and the within-province-month rule (all target months) for the
#swap-unit independence test of 82 (user 2026-11-04) -> skill/dhw_unit_counts.npz (copy to data/skill/)
U={}
for l in ([] if INITMONTH else range(7)):
	for metric in ["sedi_k","sedi_within"]:
		cf,cc,PN,mix=CNT[l][metric]
		w=mix[...,None].astype(float)
		U[metric + "_f" + str(l+1)]=(w*cf).sum(1)
		U[metric + "_c" + str(l+1)]=(w*cc).sum(1)
		U[metric + "_pn" + str(l+1)]=(w*PN).sum(1)
if not INITMONTH:
	np.savez(SK + "dhw_unit_counts" + TSX + ".npz",rnames=rnames,years=years,**U)
if "unitsonly" in sys.argv[1:]:
	sys.exit()
pb=np.arange(NB)/1000
def scores(h):
	"""h: (..., bins, 2) -> ROC area, Brier score, SEDI of p >= 0.5."""
	pos,neg=h[...,1].astype(float),h[...,0].astype(float)
	auc=(pos*(np.cumsum(neg,-1)-neg+0.5*neg)).sum(-1)/(pos.sum(-1)*neg.sum(-1))
	bs=(pos*(pb-1)**2+neg*pb**2).sum(-1)/(pos.sum(-1)+neg.sum(-1))
	yes=pb>=0.5
	H_=pos[...,yes].sum(-1)/pos.sum(-1)
	F_=neg[...,yes].sum(-1)/neg.sum(-1)
	with np.errstate(divide="ignore",invalid="ignore"):
		sedi=(np.log(F_)-np.log(H_)-np.log(1-F_)+np.log(1-H_))/(np.log(F_)+np.log(H_)+np.log(1-F_)+np.log(1-H_))
	return dict(roc=auc,brier=bs,sedi=sedi)
def compare(f,c):
	return dict(roc=f["roc"]-c["roc"],bss=1-f["brier"]/c["brier"],sedi=f["sedi"]-c["sedi"])
flips=rng.random((NPERM,Ny))<0.5
boots=np.stack([np.bincount(rng.integers(0,Ny,Ny),minlength=Ny) for i in range(NBOOT)]).astype(float)
EXTRA=["hit_rate","false_alarm_rate","false_alarm_ratio","freq_bias"]     #reported without test (SI figure 78): _P1 = 50% rule, _P2 = tuned k
rows=[]
for (l,s),hf in HF.items():
	hc=HC[(l,s)]
	vf,vc=scores(hf.sum(0)),scores(hc.sum(0))
	obs=compare(vf,vc)
	#Permutations: swapped years take the other source (linear in the year histograms)
	sh=(flips.astype(float)@(hc-hf).reshape(Ny,-1)).reshape(NPERM,NB,2)
	a=hf.sum(0)[None]+sh
	b=hc.sum(0)[None]-sh
	null=compare(scores(a),scores(b))
	bf,bc=scores(np.einsum("by,yko->bko",boots,hf)),scores(np.einsum("by,yko->bko",boots,hc))
	bd=compare(bf,bc)
	for k,v in obs.items():
		base=k if k!="bss" else "brier"
		q=np.nanquantile(null[k],QQ)
		rows.append(dict(stratum=s,lead=l+1,metric=k,value=vf[base] if k!="bss" else v,clim=vc[base] if k!="bss" else 0.0,
			diff=v,diff_lo=np.nanquantile(bd[k],0.025),diff_hi=np.nanquantile(bd[k],0.975),
			lo=np.nanquantile(bf[base] if k!="bss" else bd[k],0.025),hi=np.nanquantile(bf[base] if k!="bss" else bd[k],0.975),
			clim_lo=np.nanquantile(bc[base],0.025) if k!="bss" else 0.0,clim_hi=np.nanquantile(bc[base],0.975) if k!="bss" else 0.0,
			null_median=np.nanmedian(null[k]),null_q=q,p_value=(np.sum(null[k]>=v)+1)/(np.isfinite(null[k]).sum()+1),
			significant=bool(v>q)))
	#50% rule: hit rate, false alarm rate / ratio, frequency bias of forecast and climatology (no test; SI figure 78)
	yes=pb>=0.5
	ct=lambda h_:yesno_metrics(h_[yes,1].sum(),h_[~yes,1].sum(),h_[yes,0].sum(),h_[~yes,0].sum())
	ef,ec=ct(hf.sum(0)),ct(hc.sum(0))
	for k in EXTRA:
		rows.append(dict(stratum=s,lead=l+1,metric=k + "_P1",value=float(ef[k]),clim=float(ec[k])))
def sedi_c(h,fa,npos,nneg):
	return yesno_metrics(h,npos-h,fa,nneg-fa)["sedi"]
cstrata={**{s:(m,np.ones(R_,bool)) for s,m in strata.items()},**({} if INITMONTH else {r:(np.ones((Ny,12),bool),rnames==r) for r in rnames if r!="none"})}
for l in range(7):
	for metric,(cf,cc,PN,mix) in CNT[l].items():
		for s,(m,rm) in cstrata.items():
			if metric=="sedi_within_month" and s not in strata:
				continue
			w=(m[:,:,None]&rm[None,None,:]&mix).astype(float)          #(year, month, region)
			yf=np.einsum("ymr,ymro->yo",w,cf)                         #per year: hits, false alarms
			yc=np.einsum("ymr,ymro->yo",w,cc)
			yn=np.einsum("ymr,ymro->yo",w,PN)                         #per year: non-events, events
			if yn[:,1].sum()==0 or yn[:,0].sum()==0:
				continue
			tot=lambda a:tuple(a.sum(0))
			vf,vc=sedi_c(*tot(yf),yn[:,1].sum(),yn[:,0].sum()),sedi_c(*tot(yc),yn[:,1].sum(),yn[:,0].sum())
			F_=flips.astype(float)
			af,ac=yf.sum(0)[None]+F_@(yc-yf),yc.sum(0)[None]+F_@(yf-yc)
			null=sedi_c(af[:,0],af[:,1],yn[:,1].sum(),yn[:,0].sum())-sedi_c(ac[:,0],ac[:,1],yn[:,1].sum(),yn[:,0].sum())
			B=boots
			bf=sedi_c(*(B@yf).T,B@yn[:,1],B@yn[:,0])
			bc=sedi_c(*(B@yc).T,B@yn[:,1],B@yn[:,0])
			q=np.nanquantile(null,QQ)
			rows.append(dict(stratum=s,lead=l+1,metric=metric,value=vf,clim=vc,diff=vf-vc,diff_lo=np.nanquantile(bf-bc,0.025),
				diff_hi=np.nanquantile(bf-bc,0.975),lo=np.nanquantile(bf,0.025),hi=np.nanquantile(bf,0.975),
				clim_lo=np.nanquantile(bc,0.025),clim_hi=np.nanquantile(bc,0.975),null_median=np.nanmedian(null),null_q=q,
				p_value=(np.sum(null>=vf-vc)+1)/(np.isfinite(null).sum()+1),significant=bool(vf-vc>q),
				max_year_share=yn[:,1].max()/yn[:,1].sum()))
			if metric=="sedi_k":
				ef=yesno_metrics(yf[:,0].sum(),yn[:,1].sum()-yf[:,0].sum(),yf[:,1].sum(),yn[:,0].sum()-yf[:,1].sum())
				ec=yesno_metrics(yc[:,0].sum(),yn[:,1].sum()-yc[:,0].sum(),yc[:,1].sum(),yn[:,0].sum()-yc[:,1].sum())
				for k in EXTRA:
					rows.append(dict(stratum=s,lead=l+1,metric=k + "_P2",value=float(ef[k]),clim=float(ec[k])))
R=pd.DataFrame(rows)
R.to_csv(SK + "dhw_vs_clim" + ("_tm" if INITMONTH else "") + TSX + ".csv",index=False)
pd.set_option("display.width",250)
print(R.pivot_table(index=["metric","stratum"],columns="lead",values=["value","clim","significant","max_year_share"]).round(3).to_string())

#### Timing at individual cells: SEDI within cell x calendar month over years (user 2026-11-01) ####
#Complete years of each lead (all 12 target months forecast); cell-months with observations in all of them and both
#outcomes. In every cell-month the observed number of years with DHW >= 4 is called yes from the top of the member
#count (ties share the remaining calls): only WHICH years is scored; contingency pooled over cell-months, per region and
#pooled. No climatological reference (within a cell-month the LOYO climatology varies only by the left-out year):
#test against zero, null = one random permutation of the years per region applied to all its cells' forecasts (all
#months together), pooled: independent per region (as 75). 200 permutations (cost). -> skill/dhw_within_site_sedi.csv
NPERM_S=200
prs=np.random.default_rng(17)
srows=[]
for l in ([] if "nosite" in sys.argv[1:] or INITMONTH else range(7)):
	yok=[yi for yi in range(Ny) if all((C[l,yi,m]!=255).any() for m in range(12))]
	f=C[l][yok].reshape(len(yok),-1)
	o=ob[yok].reshape(len(yok),-1)
	gm=np.flatnonzero((o>=0).all(0)&(f!=255).all(0)&(o==1).any(0)&(o==0).any(0))
	f,o=f[:,gm],o[:,gm].astype(np.int64)
	G_=len(gm)
	greg=rcode[gm%nc]
	Yv=len(yok)
	base=np.arange(G_,dtype=np.int64)[None]*52
	npos=o.sum(0)
	def region_counts(fx):
		"""Hits and false alarms per region of the within-cell-month rule for member counts fx (years, groups)."""
		h=np.bincount((base+fx.astype(np.int64)*2+o).ravel(),minlength=G_*52).reshape(G_,26,2).astype(np.float32)
		tot=h.sum(-1)
		above=rcum(tot,-1)-tot
		w=np.clip((npos[:,None]-above)/np.maximum(tot,1),0,1)
		return np.stack([np.bincount(greg,weights=(w*h[...,1]).sum(-1),minlength=R_),np.bincount(greg,weights=(w*h[...,0]).sum(-1),minlength=R_)],1)
	obs_c=region_counts(f)
	NPr=np.bincount(greg,weights=npos,minlength=R_)
	NNr=np.bincount(greg,weights=Yv-npos,minlength=R_)
	null=np.empty((NPERM_S,R_,2))
	for b in range(NPERM_S):
		Pm=np.stack([prs.permutation(Yv) for r in range(R_)],1)       #(years, regions)
		null[b]=region_counts(np.take_along_axis(f,Pm[:,greg],0))
	for s,rm in [("All",rnames!="none")]+[(r,rnames==r) for r in rnames if r!="none"]:
		if NPr[rm].sum()==0:
			continue
		v=float(sedi_c(*obs_c[rm].sum(0),NPr[rm].sum(),NNr[rm].sum()))
		nd=sedi_c(null[:,rm,0].sum(1),null[:,rm,1].sum(1),NPr[rm].sum(),NNr[rm].sum())
		ev_year=((o==1)&rm[greg][None]).sum(1)
		q=np.nanquantile(nd,QQ)
		srows.append(dict(region=s,lead=l+1,metric="sedi_within_site",value=v,null_median=np.nanmedian(nd),null_q=q,
			p_value=(np.sum(nd>=v)+1)/(np.isfinite(nd).sum()+1),significant=bool(v>q),n_groups=int(rm[greg].sum()),
			n_years=Yv,max_year_share=ev_year.max()/ev_year.sum()))
	print("within-site lead",l+1,flush=True)
SR=pd.DataFrame(srows)
if len(SR):
	SR.to_csv(SK + "dhw_within_site_sedi" + TSX + ".csv",index=False)
	print(SR.pivot_table(index="region",columns="lead",values=["value","significant","max_year_share"]).round(3).to_string())
