import sys
import os
import glob
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *
from skillplots import yesno_metrics

#Past-only ("no future data") DHW skill (user 2026-11-18; DHW counterpart of 106, same structure as 102 after). For each start
#year Y0 with an expanding-window bias adjustment fit_2002-(Y0-1) (Andreas; frozen rule: this one fit for every forecast of the
#row): forecast probability = members 0-24 >= threshold / 25 (57 fit=<end> cell counts); k tuned per coral reef province and lead
#to frequency bias 1 on the training target months (< Y0-01, all hindcast years from 1985: the reforecasts of the same fit, as an
#operational centre would tune); past-only climatology = calendar-month frequency of observed DHW >= threshold per cell over the
#years before Y0 (for training years without the year itself, as 102); its k tuned the same way. Test = forecasts of the
#expanding window from Y0 (coracle_utils.PAST_ONLY_TEST: "init" -> initialised from Y0-01, so the window of lead l starts at
#Y0-01 + l - 1; "target" -> target months from Y0-01) to HINDCAST_END, forecast coral reef provinces, cells and months valid in
#all systems. Reference on the same cell-months: the main product (bias adjustment 2002-2025, 57's counts) with the
#leave-one-year-out k (as 79 / 76 sedi_k) and the LOYO climatology (as 76) with its LOYO k; and the leave-out test's product (user
#2026-11-20: system "L5YO (LOYO)" = leave-5-years-out bias adjustment, 57 fit=l5yo counts, LOYO k), so that 108 e can show the
#leave-out test on the same test years (2016-2024) as the rolling test. Scores per lead: ROC area of the
#probability, and H / F / false alarm ratio / frequency bias / SEDI of the tuned rule; pooled over the provinces (group
#"Global", province-specific k) and per province. No significance tests (overlapping expanding windows, few events).
#Rolling design (user 2026-11-18, MAIN: closest to the operational product): every test year Y is forecast with fit_2002-(Y-1),
#k and climatology from years < Y, scored on the target months of Y only (design "rolling", one row per year, and "All" = contingency
#tables and histograms summed over the test years); "frozen" rows (design column) = the expanding windows above.
#Usage: python 104_dhw_past_only.py [t8] (HPC, after 57 fit=<end> for every fit and year; 4 CPUs, ~20 min)
#Output: OUT_DIR/skill/expanding/dhw_past_only[_t8].csv (copy to data/skill/expanding/); read by 108 (rolling_strata) and 78 pastonly. The frozen
#rows are still computed (same loop) but no longer shown (107 removed 2026-11-20).
THR=8 if "t8" in sys.argv[1:] else 4
TSX="" if THR==4 else "_t" + str(THR)
NB=1001          #probability bins of 1/1000 (members: count x 40)
FITS=expanding_fits()
print("Fits:",FITS,"; test rule:",PAST_ONLY_TEST,flush=True)

O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc")[["obs"]] for p in range(1,9)],dim="coord_id")
ids=O.coord_id.values
PM=pd.read_csv("data/pixel_map.csv",usecols=["coord_id","region"]).drop_duplicates("coord_id").set_index("coord_id").region
rnames,rcode=np.unique(PM.reindex(ids).fillna("none").values,return_inverse=True)
inprov=np.isin(rnames[rcode],FORECAST_PROVINCES)
R_=len(rnames)
PROV=[r for r in range(R_) if rnames[r] in FORECAST_PROVINCES]
months=pd.DatetimeIndex(O.month.values).to_period("M")
years=np.arange(1985,HINDCAST_END.year+1)
Ny,nc=len(years),len(ids)
ob=np.full((Ny,12,nc),-1,np.int8)
for i,m in enumerate(months):
	if m.year in years and m<=HINDCAST_END:
		v=O.obs.isel(month=i).values
		ob[m.year-years[0],m.month-1]=np.where(np.isfinite(v)&inprov,(v>=THR).astype(np.int8),-1)
del O
tidx=(np.arange(Ny)[:,None]*12+np.arange(12)[None])           #target month index from 1985-01
end_idx=(HINDCAST_END.year-years[0])*12+HINDCAST_END.month-1
#Strata of the rolling pooled scores (user 2026-11-20, past-only counterpart of 78): target months in the El Nino windows (as 76)
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
tmon=pd.period_range(str(years[0]) + "-01",str(years[-1]) + "-12",freq="M").values.reshape(Ny,12)
eln=np.array([[any(pd.Period(a,"M")<=t<=pd.Period(b,"M") for a,b in windows) for t in row] for row in tmon])
STRATA={"All":np.ones((Ny,12),bool),"El Nino":eln,"non-El Nino":~eln}
ROLLS={}

def load_counts(d):
	"""57's member counts -> (lead, year, month, cell) by TARGET month (255 = missing)."""
	C=np.full((7,Ny,12,nc),255,np.uint8)
	fs=sorted(glob.glob(d + "cell_counts" + str(THR) + "_*.npz"))
	assert fs,d
	for f in fs:
		z=np.load(f)
		assert (z["coord_id"]==ids).all()
		for init,c in zip(z["inits"],z["counts"]):
			init=pd.Period(init,"M")
			for l in range(7):
				t=init+l
				if t.year in years and t<=HINDCAST_END:
					C[l,t.year-years[0],t.month-1]=c[l]
	return C
def clim_key(ev,nv,own_e=None,own_v=None):
	with np.errstate(invalid="ignore",divide="ignore"):
		p=(ev-own_e)/(nv-own_v) if own_e is not None else ev/nv
	return np.where(np.isfinite(p),np.rint(p*1000),-1).astype(np.int16)
#Main LOYO climatology (as 76)
EV,NV=(ob==1).sum(0),(ob>=0).sum(0)
ckey_loyo=np.stack([clim_key(EV,NV,(ob[y]==1),(ob[y]>=0)) for y in range(Ny)])
C_main=load_counts(OUT_DIR + "skill/cell_counts/")
C_l5=load_counts(OUT_DIR + "skill/l5yo/cell_counts/")
print("Main and L5YO counts loaded",flush=True)

def hist(key,valid,obs):
	"""(month, cell) arrays -> histogram (month, region, bin, obs)."""
	mk=(np.arange(12,dtype=np.int64)[:,None]*R_+rcode[None].astype(np.int64))*NB*2
	return np.bincount((mk+key.astype(np.int64)*2+obs)[valid],minlength=12*R_*NB*2).reshape(12,R_,NB,2)
def rcum(h):
	return np.flip(np.cumsum(np.flip(h,-2),-2),-2)
def tune(h):
	"""h (..., region, bin, obs) -> bin index per region with frequency bias closest to 1 (yes = score >= bin)."""
	yes=rcum(h.sum(-1,keepdims=True))[...,0]
	bias=yes/np.maximum(h[...,1].sum(-1,keepdims=True),1)
	return np.argmin(np.abs(bias-1),-1)
def apply_k(h,b):
	"""h (region, bin, obs), b (region,) -> contingency (region, 2: hits/misses... as [yes_event, no_event, yes_non, no_non])."""
	cs=rcum(h)
	yes=np.take_along_axis(cs,b[:,None,None],1)[:,0,:]        #(region, obs) at or above the threshold
	tot=h.sum(1)
	return np.stack([yes[:,1],tot[:,1]-yes[:,1],yes[:,0],tot[:,0]-yes[:,0]],1)
def auc(h):
	"""h (bin, obs) -> ROC area (ties count half)."""
	pos,neg=h[:,1].astype(float),h[:,0].astype(float)
	if pos.sum()==0 or neg.sum()==0:
		return np.nan
	below=np.cumsum(neg)-neg
	return float((pos*(below+0.5*neg)).sum()/(pos.sum()*neg.sum()))
def score_rows(base,system,lead,tab,te):
	"""tab (region, 4) contingency, te (region, bin, obs) test histogram -> rows for Global (provinces pooled) and each province."""
	out=[]
	for g,rs in [("Global",PROV)]+[(rnames[r],[r]) for r in PROV]:
		c=tab[rs].sum(0)
		if c[0]+c[1]==0:
			continue
		s=yesno_metrics(*c)
		out.append(dict(base,group=g,system=system,lead=lead,n=int(c.sum()),n_events=int(c[0]+c[1]),roc=auc(te[rs].sum(0)),
			**{k:float(v) for k,v in s.items()}))
	return out

rows=[]
ROLL={}
def roll_strata(sys_,l,Hk,b,Y0,ry):
	"""Rolling test year Y0: contingency and histogram per stratum (Hk (year, month, region, bin, obs), b (region,) thresholds)."""
	yi=Y0-years[0]
	for st,M in STRATA.items():
		te=np.einsum("m,mrbo->rbo",(ry[yi]&M[yi]).astype(np.int64),Hk[yi])
		ROLLS.setdefault((sys_,l,st),[]).append((Y0,apply_k(te,b),te))
for fit in FITS:
	Y0=fit+1
	if Y0>HINDCAST_END.year:
		continue
	y0=(Y0-years[0])*12
	C_fit=load_counts(OUT_DIR + "skill/expanding/fit_2002-" + str(fit) + "/cell_counts/")
	#Past-only climatology: years < Y0 (training years without their own year)
	past=years<Y0
	ev,nv=(ob[past]==1).sum(0),(ob[past]>=0).sum(0)
	ckey_past=np.stack([clim_key(ev,nv,(ob[y]==1),(ob[y]>=0)) if past[y] else clim_key(ev,nv) for y in range(Ny)])
	train=tidx<y0
	for l in range(7):
		start=y0+(l if PAST_ONLY_TEST=="init" else 0)
		test=(tidx>=start)&(tidx<=end_idx)
		H={k:np.zeros((Ny,12,R_,NB,2),np.int64) for k in ["fit","main","l5","cp","cl"]}
		for yi in range(Ny):
			valid=(C_fit[l,yi]!=255)&(C_main[l,yi]!=255)&(C_l5[l,yi]!=255)&(ob[yi]>=0)&(ckey_past[yi]>=0)&(ckey_loyo[yi]>=0)
			H["fit"][yi]=hist(C_fit[l,yi].astype(np.int64)*40,valid,ob[yi])
			H["main"][yi]=hist(C_main[l,yi].astype(np.int64)*40,valid,ob[yi])
			H["l5"][yi]=hist(C_l5[l,yi].astype(np.int64)*40,valid,ob[yi])
			H["cp"][yi]=hist(ckey_past[yi],valid,ob[yi])
			H["cl"][yi]=hist(ckey_loyo[yi],valid,ob[yi])
		trm,tem=train.astype(np.int64),test.astype(np.int64)
		base=dict(design="frozen",start_year=Y0,fit="2002-" + str(fit),threshold=THR,test_rule=PAST_ONLY_TEST,
			test_start=str(pd.Period("1985-01","M")+int(start)),train_n=int(np.einsum("ym,ymrbo->",trm,H["fit"])),
			train_events=int(np.einsum("ym,ymrb->",trm,H["fit"][...,1])))
		#Rolling (user 2026-11-18): test = the target months of year Y0 only, same fit, k and climatology
		ry=(tidx//12==Y0-years[0])&(tidx<=end_idx)
		rym=ry.astype(np.int64)
		rbase=dict(base,design="rolling",test_start=str(Y0) + "-01")
		#Past-only: k and climatology k tuned on the training months
		for sys_,key in [("Past-only","fit"),("Past-only clim","cp")]:
			tr=np.einsum("ym,ymrbo->rbo",trm,H[key])
			b=tune(tr)
			te=np.einsum("ym,ymrbo->rbo",tem,H[key])
			rows+=score_rows(base,sys_,l+1,apply_k(te,b),te)
			if ry.any():
				te=np.einsum("ym,ymrbo->rbo",rym,H[key])
				tab=apply_k(te,b)
				rows+=score_rows(rbase,sys_,l+1,tab,te)
				ROLL.setdefault((sys_,l+1),[]).append((tab,te))
				roll_strata(sys_,l+1,H[key],b,Y0,ry)
		#Past-only 50% rule (user 2026-11-18): >= 13 of 25 members (bin 13 x 40), no tuning; same score as the k rule, so no ROC area
		b50=np.full(R_,13*40)
		for d_,bs,msk in [(base,"frozen",tem)]+([(rbase,"rolling",rym)] if ry.any() else []):
			te=np.einsum("ym,ymrbo->rbo",msk,H["fit"])
			tab=apply_k(te,b50)
			rows+=[dict(r,roc=np.nan) for r in score_rows(d_,"Past-only (50%)",l+1,tab,te)]
			if bs=="rolling":
				ROLL.setdefault(("Past-only (50%)",l+1),[]).append((tab,te))
		if ry.any():
			roll_strata("Past-only (50%)",l+1,H["fit"],b50,Y0,ry)
			roll_strata("Past-only clim (50%)",l+1,H["cp"],np.full(R_,500),Y0,ry)      #climatological probability >= 0.5
		#Main: leave-one-year-out k (all hindcast months of the other years)
		for sys_,key in [("Main (LOYO)","main"),("L5YO (LOYO)","l5"),("Main clim (LOYO)","cl")]:
			Hy=H[key].sum(1)                                        #(year, region, bin, obs)
			b=tune(Hy.sum(0)[None]-Hy)                               #(year, region)
			tab=np.zeros((R_,4),np.int64)
			te=np.einsum("ym,ymrbo->rbo",tem,H[key])
			for yi in np.flatnonzero(test.any(1)):
				hy=np.einsum("m,mrbo->rbo",test[yi].astype(np.int64),H[key][yi])
				tab+=apply_k(hy,b[yi])
			rows+=score_rows(base,sys_,l+1,tab,te)
			if ry.any():
				yi=Y0-years[0]
				te=np.einsum("m,mrbo->rbo",ry[yi].astype(np.int64),H[key][yi])
				tab=apply_k(te,b[yi])
				rows+=score_rows(rbase,sys_,l+1,tab,te)
				ROLL.setdefault((sys_,l+1),[]).append((tab,te))
				roll_strata(sys_,l+1,H[key],b[yi],Y0,ry)
		print(Y0,"lead",l+1,flush=True)
	R=pd.DataFrame(rows)
	r=R[(R.start_year==Y0)&(R.group=="Global")&(R.design=="frozen")]
	print(Y0,"SEDI by lead:",{s:g.sedi.round(2).tolist() for s,g in r.groupby("system")},flush=True)
	del C_fit
#Rolling, pooled over all test years (contingency tables and histograms summed; start_year = "All")
TY=sorted(f+1 for f in FITS if f+1<=HINDCAST_END.year)
for (sys_,l),v in ROLL.items():
	new=score_rows(dict(design="rolling",start_year="All",fit="rolling",threshold=THR,test_rule=PAST_ONLY_TEST,
		test_start=str(TY[0]) + "-01"),sys_,l,sum(t for t,_ in v),sum(h for _,h in v))
	rows+=[dict(r,roc=np.nan) if sys_=="Past-only (50%)" else r for r in new]
#Rolling, pooled per stratum (design "rolling_strata"; all test years and test years to 2024 = the bleaching test period)
for (sys_,l,st),v in ROLLS.items():
	for ymax in [TY[-1],2024]:
		vv=[(t,h) for y,t,h in v if y<=ymax]
		new=score_rows(dict(design="rolling_strata",start_year="All",period=str(TY[0]) + "-" + str(ymax),stratum=st,fit="rolling",
			threshold=THR,test_rule=PAST_ONLY_TEST,test_start=str(TY[0]) + "-01"),sys_,l,sum(t for t,_ in vv),sum(h for _,h in vv))
		rows+=[dict(r,roc=np.nan) if "(50%)" in sys_ else r for r in new]
od=OUT_DIR + "skill/expanding/"
os.makedirs(od,exist_ok=True)
pd.DataFrame(rows).to_csv(od + "dhw_past_only" + TSX + ".csv",index=False)
print("Saved",od + "dhw_past_only" + TSX + ".csv")
