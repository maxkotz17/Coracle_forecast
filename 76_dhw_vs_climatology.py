import glob
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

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
#Inputs: 57's cell counts (OUT_DIR/skill/cell_counts/), 22's observed DHW. Output: OUT_DIR/skill/dhw_vs_clim.csv
#(copy to data/skill/). HPC: 4 CPUs (memory), ~20 min.
NPERM=1000
QQ=0.95     #one-sided test at 5% (user 2026-11-01; was the 97.5th percentile)
NBOOT=500
NB=1001
rng=np.random.default_rng(14)
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc")[["obs"]] for p in range(1,9)],dim="coord_id")
ids=O.coord_id.values
months=pd.DatetimeIndex(O.month.values).to_period("M")
years=np.arange(1985,HINDCAST_END.year+1)
Ny,nc=len(years),len(ids)
ob=np.full((Ny,12,nc),-1,np.int8)
for i,m in enumerate(months):
	if m.year in years and m<=HINDCAST_END:
		v=O.obs.isel(month=i).values
		ob[m.year-years[0],m.month-1]=np.where(np.isfinite(v),(v>=4).astype(np.int8),-1)
#LOYO climatological probability per (year, calendar month, cell), binned to 1/1000
ev=(ob==1).sum(0)
nv=(ob>=0).sum(0)
with np.errstate(invalid="ignore",divide="ignore"):
	pc=(ev[None]-(ob==1))/(nv[None]-(ob>=0))
ckey=np.where(np.isfinite(pc),np.rint(pc*1000),-1).astype(np.int16)
del pc
C=np.full((7,Ny,12,nc),255,np.uint8)
for f in sorted(glob.glob(OUT_DIR + "skill/cell_counts/cell_counts4_*.npz")):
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

#Histograms (year, stratum, probability bin x observed) for forecast and climatology on the same valid cell-months
mkey=np.arange(12,dtype=np.int64).reshape(12,1)*NB*2
def year_hist(key,valid,obs):
	h=np.bincount((mkey+key.astype(np.int64)*2+obs)[valid],minlength=12*NB*2).reshape(12,NB,2)
	return h
HF,HC={},{}
for l in range(7):
	hf=np.zeros((Ny,12,NB,2),np.int64)
	hc=np.zeros((Ny,12,NB,2),np.int64)
	for yi in range(Ny):
		c=C[l,yi]
		valid=(c!=255)&(ob[yi]>=0)&(ckey[yi]>=0)
		hf[yi]=year_hist(c.astype(np.int64)*40,valid,ob[yi])
		hc[yi]=year_hist(ckey[yi],valid,ob[yi])
	for s,m in strata.items():
		HF[(l,s)]=np.einsum("ym,ymbo->ybo",m.astype(np.int64),hf)
		HC[(l,s)]=np.einsum("ym,ymbo->ybo",m.astype(np.int64),hc)
	print("lead",l+1,"histograms",flush=True)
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
R=pd.DataFrame(rows)
R.to_csv(OUT_DIR + "skill/dhw_vs_clim.csv",index=False)
pd.set_option("display.width",250)
print(R.pivot_table(index=["metric","stratum"],columns="lead",values=["value","clim","significant"]).round(3).to_string())
