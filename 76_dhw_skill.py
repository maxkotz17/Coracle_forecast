import sys
import glob
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *
from skilltests import swaps,pvalue,score_rows,test_roc_hist,sedi,ALPHA,MIN_YEARS

#Hindcast skill for DHW >= 4 of the two independent tests (user 2026-12-06: one script and one scoring for both; replaces 76_dhw_vs_climatology, 104_dhw_past_only,
#59_anomcorr_shuffle and 23 / 24, now in legacy/). Cells: forecast locations with Coral/Algae (coracle_utils.forecast_cells), each cell-month counted equally.
#Forecast probability = members 0-24 >= 4 (57's cell counts) vs observed CoralTemp DHW (22), target months to HINDCAST_END.
# leaveout  leave-5-years-out bias adjustment (57 fit=l5yo), k and climatology leave-one-year-out, all years 1985 - April 2026
# pastonly  every test year Y of 2016-2024 from the bias adjustment fit_2002-(Y-1) (57 fit=<Y-1>); k tuned on that fit's reforecasts of target months before
#           Y, climatology from the years before Y
# leaveout_2016-2024  the leaveout forecasts scored on the test years of pastonly
#Climatology = frequency of observed DHW >= 4 per cell and calendar month (other / earlier years), with the 50% rule and with its own k tuned the same way (reference of the respective forecast rule); k per coral reef province
#and lead to frequency bias 1. Scores and year-swap tests: skilltests.py (ROC, SEDI, H, F, FAR, bias of the 50% rule P1 and the tuned k P2).
#Anomaly correlation: % of forecast cells with DHW >= 4 (ensemble mean of the members' % = mean probability over the cells) vs observed, every target month and
#lead, each minus its own calendar-month mean over the evaluated years; null = target years of the forecast shuffled (5000), reference zero. Column clim 0.
#value_area: the same with cells weighted by reef area (csv only).
#Strata: all / El Nino windows / other target months; stratum tm01-tm12 (leaveout only) = target calendar months, for the figure by initialisation month.
#Temporal skill (leaveout): SEDI within cell x calendar month over years (the observed number of years >= 4 called from the top of the member count), pooled and per
#province, vs years permuted (one order for all cells, 1,000) -> dhw_within_site_sedi.csv.
#Usage: python 76_dhw_skill.py leaveout|pastonly (HPC, 8 CPUs for memory). Outputs: OUT_DIR/skill/dhw4/skill_<design>.csv (copy to data/skill/dhw4/)

DESIGN=sys.argv[1]
assert DESIGN in ("leaveout","pastonly")
THR=4
NB=1001
TEST_YEARS=list(range(2016,2025))
OD=OUT_DIR + "skill/dhw4/"
os.makedirs(OD,exist_ok=True)
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc")[["obs"]] for p in range(1,9)],dim="coord_id")
ids_all=O.coord_id.values
reg_all=pd.read_csv("data/pixel_map.csv",usecols=["coord_id","region"]).drop_duplicates("coord_id").set_index("coord_id").region.reindex(ids_all).values
cells=np.flatnonzero(forecast_cells(ids_all,reg_all))
ids=ids_all[cells]
area=reef_weights(ids)
PROV=FORECAST_PROVINCES
rcode=np.array([PROV.index(r) for r in reg_all[cells]])
R_,nc=len(PROV),len(ids)
years=np.arange(1985,HINDCAST_END.year+1)
Ny=len(years)
print(DESIGN,nc,"cells",dict(zip(PROV,np.bincount(rcode))),flush=True)
ob=np.full((Ny,12,nc),-1,np.int8)
for i,m in enumerate(pd.DatetimeIndex(O.month.values).to_period("M")):
	if m.year in years and m<=HINDCAST_END:
		v=O.obs.isel(month=i).values[cells]
		ob[m.year-years[0],m.month-1]=np.where(np.isfinite(v),(v>=THR).astype(np.int8),-1)
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
tm=pd.period_range(str(years[0]) + "-01",str(years[-1]) + "-12",freq="M").values.reshape(Ny,12)
eln=np.array([[any(pd.Period(a,"M")<=t<=pd.Period(b,"M") for a,b in windows) for t in row] for row in tm])

def load_counts(d):
	"""57's member counts -> (lead, year, month, cell) by TARGET month (255 = missing)."""
	C=np.full((7,Ny,12,nc),255,np.uint8)
	fs=sorted(glob.glob(d + "cell_counts" + str(THR) + "_*.npz"))
	assert fs,d
	for f in fs:
		z=np.load(f)
		assert (z["coord_id"]==ids_all).all()
		for init,c in zip(z["inits"],z["counts"]):
			init=pd.Period(init,"M")
			for l in range(7):
				t=init+l
				if t.year in years and t<=HINDCAST_END:
					C[l,t.year-years[0],t.month-1]=c[l][cells]
	return C
def clim_key(ev,nv,own_e=0,own_v=0):
	with np.errstate(invalid="ignore",divide="ignore"):
		p=(ev-own_e)/(nv-own_v)
	return np.where(np.isfinite(p),np.rint(p*1000),-1).astype(np.int16)
mkey=(np.arange(12,dtype=np.int64)[:,None]*R_+rcode[None])*NB*2
def hist(key,valid,obs):
	"""(month, cell) arrays -> histogram (month, province, probability bin of 1/1000, obs)."""
	return np.bincount((mkey+key.astype(np.int64)*2+obs)[valid],minlength=12*R_*NB*2).reshape(12,R_,NB,2)
def rcum(h,ax=-2):
	return np.flip(np.cumsum(np.flip(h,ax),ax),ax)
def tune(h):
	"""h (..., province, bin, obs) -> lowest bin per province with frequency bias closest to 1 (yes = probability >= bin)."""
	yes=rcum(h.sum(-1,keepdims=True))[...,0]
	return np.argmin(np.abs(yes/np.maximum(h[...,1].sum(-1,keepdims=True),1)-1),-1)
def calls(h,b):
	"""h (month, province, bin, obs), b (province,) -> [hits, false alarms] (month, province, 2)."""
	ix=np.broadcast_to(np.asarray(b)[None,:,None,None],h.shape[:2]+(1,2))
	return np.take_along_axis(rcum(h),ix,2)[:,:,0,::-1]

#### Per lead, year and month: calls of the two rules and the tuned climatology, histograms, % of cells ####
EY=list(range(Ny)) if DESIGN=="leaveout" else [y-years[0] for y in TEST_YEARS]
B50=np.full(R_,500)
K1,K2,KC1,KC,PN=[np.zeros((7,Ny,12,R_,2)) for _ in range(5)]
HF,HC=[np.zeros((7,Ny,12,NB,2),np.int32) for _ in range(2)]
EXT={k:np.full((7,Ny,12),np.nan) for k in ["fc","ob","fc_area","ob_area"]}
krows=[]
def extent(l,yi,c,valid):
	for m in range(12):
		v=valid[m]
		if v.any():
			p,o=c[m][v]/25,ob[yi,m][v]
			EXT["fc"][l,yi,m],EXT["ob"][l,yi,m]=100*p.mean(),100*o.mean()
			EXT["fc_area"][l,yi,m],EXT["ob_area"][l,yi,m]=100*np.average(p,weights=area[v]),100*np.average(o,weights=area[v])
def store(l,yi,hf,hc,bf,bc,c,valid):
	K1[l,yi],K2[l,yi],KC1[l,yi],KC[l,yi]=calls(hf,B50),calls(hf,bf),calls(hc,B50),calls(hc,bc)
	PN[l,yi]=hf.sum(2)[...,::-1]
	HF[l,yi],HC[l,yi]=hf.sum(1),hc.sum(1)
	extent(l,yi,c,valid)
	krows.extend(dict(design=DESIGN,lead=l+1,year=int(years[yi]),region=PROV[r],k=np.ceil(bf[r]/40)/25) for r in range(R_))
if DESIGN=="leaveout":
	C=load_counts(OUT_DIR + "skill/l5yo/cell_counts/")
	ev,nv=(ob==1).sum(0),(ob>=0).sum(0)
	for l in range(7):
		hf,hc=[np.zeros((Ny,12,R_,NB,2),np.int64) for _ in range(2)]
		V=[]
		for yi in range(Ny):
			ck=clim_key(ev,nv,ob[yi]==1,ob[yi]>=0)
			V.append((C[l,yi]!=255)&(ob[yi]>=0)&(ck>=0))
			hf[yi],hc[yi]=hist(C[l,yi].astype(np.int64)*40,V[-1],ob[yi]),hist(ck,V[-1],ob[yi])
		tf,tc=hf.sum((0,1)),hc.sum((0,1))
		for yi in range(Ny):
			store(l,yi,hf[yi],hc[yi],tune(tf-hf[yi].sum(0)),tune(tc-hc[yi].sum(0)),C[l,yi],V[yi])
		print("lead",l+1,flush=True)
else:
	for Y in TEST_YEARS:
		C=load_counts(OUT_DIR + "skill/expanding/fit_2002-" + str(Y-1) + "/cell_counts/")
		yt=Y-years[0]
		ev,nv=(ob[:yt]==1).sum(0),(ob[:yt]>=0).sum(0)
		for l in range(7):
			tf,tc=np.zeros((R_,NB,2),np.int64),np.zeros((R_,NB,2),np.int64)
			for yi in range(yt+1):
				ck=clim_key(ev,nv) if yi==yt else clim_key(ev,nv,ob[yi]==1,ob[yi]>=0)
				v=(C[l,yi]!=255)&(ob[yi]>=0)&(ck>=0)
				a,b=hist(C[l,yi].astype(np.int64)*40,v,ob[yi]),hist(ck,v,ob[yi])
				if yi<yt:
					tf+=a.sum(0)
					tc+=b.sum(0)
			store(l,yt,a,b,tune(tf),tune(tc),C[l,yt],v)
		print("test year",Y,flush=True)

#### Scores ####
def anomaly(x,ys):
	a=np.full(x.shape,np.nan)
	with np.errstate(invalid="ignore"):
		a[ys]=x[ys]-np.nanmean(x[ys],0)
	return a
def corr(f,o,M):
	ok=np.isfinite(f)&np.isfinite(o)&M
	return np.corrcoef(f[ok],o[ok])[0,1] if ok.sum()>3 else np.nan
def evaluate(name,ys,strata):
	rows=[]
	ys=np.asarray(ys)
	rng=np.random.default_rng(14)
	perms=[rng.permutation(len(ys)) for _ in range(5000)]
	for l in range(7):
		AF,AO,WF,WO=[anomaly(EXT[k][l],ys)[ys] for k in ["fc","ob","fc_area","ob_area"]]
		for st,M in strata.items():
			M=M[ys]
			w=M.astype(float)
			pn=np.einsum("ym,ymro->yo",w,PN[l,ys])
			use=pn.sum(1)>0
			flips,exact=swaps(int(use.sum()))
			S=lambda K:np.einsum("ym,ymro->yo",w,K[l,ys])[use]
			Hh=lambda H:np.einsum("ym,ymbo->ybo",M.astype(np.int64),H[l,ys].astype(np.int64))[use]
			pn=pn[use]
			base=dict(design=name,stratum=st,lead=l+1,n=int(pn.sum()),n_events=int(pn[:,0].sum()),n_years=int(use.sum()),
				eff_years=pn[:,0].sum()**2/(pn[:,0]**2).sum())
			rows+=score_rows(base,{"P1":S(K1),"P2":S(K2)},{"P1":S(KC1),"P2":S(KC)},pn,test_roc_hist(Hh(HF),Hh(HC),flips,exact),flips,exact)
			v=corr(AF,AO,M)
			p=pvalue(np.array([corr(AF[q],AO,M) for q in perms]),v,False)
			rows.append(dict(base,metric="anom_corr",value=v,clim=0.0,p_value=p,significant=bool(p<ALPHA) if use.sum()>=MIN_YEARS else np.nan,value_area=corr(WF,WO,M)))
	return rows
strata={"All":np.ones((Ny,12),bool),"El Nino":eln,"non-El Nino":~eln}
if DESIGN=="leaveout":
	R=evaluate("leaveout",EY,{**strata,**{"tm%02d" % (m+1):np.tile(np.arange(12)==m,(Ny,1)) for m in range(12)}})
	R+=evaluate("leaveout_2016-2024",[y-years[0] for y in TEST_YEARS],strata)
else:
	R=evaluate("pastonly",EY,strata)
R=pd.DataFrame(R)
R.to_csv(OD + "skill_" + DESIGN + ".csv",index=False)
pd.DataFrame(krows).to_csv(OD + "k_" + DESIGN + ".csv",index=False)
pd.set_option("display.width",250)
x=R[R.stratum.isin(strata)&R.metric.isin(["anom_corr","roc","sedi_P1","sedi_P2","freq_bias_P2"])]
for c in ["value","clim","p_value"]:
	print(c,"\n",x.pivot_table(index=["design","metric","stratum"],columns="lead",values=c).round(3).to_string())

#### Temporal skill: within cell x calendar month over years (as the former 76) ####
if DESIGN=="leaveout":
	prs=np.random.default_rng(17)
	rows=[]
	for l in range(7):
		yok=[yi for yi in range(Ny) if all((C[l,yi,m]!=255).any() for m in range(12))]
		f,o=C[l][yok].reshape(len(yok),-1),ob[yok].reshape(len(yok),-1)
		gm=np.flatnonzero((o>=0).all(0)&(f!=255).all(0)&(o==1).any(0)&(o==0).any(0))
		f,o=f[:,gm],o[:,gm].astype(np.int64)
		G_,Yv,greg,npos=len(gm),len(yok),rcode[gm%nc],o.sum(0)
		off=np.arange(G_,dtype=np.int64)[None]*52
		def counts(fx):
			h=np.bincount((off+fx.astype(np.int64)*2+o).ravel(),minlength=G_*52).reshape(G_,26,2).astype(np.float32)
			tot=h.sum(-1)
			w=np.clip((npos[:,None]-(rcum(tot,-1)-tot))/np.maximum(tot,1),0,1)
			return np.stack([np.bincount(greg,weights=(w*h[...,k]).sum(-1),minlength=R_) for k in (1,0)],1)
		v0=counts(f)
		nul=np.stack([counts(f[prs.permutation(Yv)]) for b in range(1000)])
		P_,N_=np.bincount(greg,weights=npos,minlength=R_),np.bincount(greg,weights=Yv-npos,minlength=R_)
		for g,rm in [("All",np.ones(R_,bool))]+[(r,np.arange(R_)==i) for i,r in enumerate(PROV)]:
			v=float(sedi(*v0[rm].sum(0),P_[rm].sum(),N_[rm].sum()))
			p=pvalue(sedi(nul[:,rm,0].sum(1),nul[:,rm,1].sum(1),P_[rm].sum(),N_[rm].sum()),v,False)
			rows.append(dict(region=g,lead=l+1,metric="sedi_within_site",value=v,p_value=p,significant=bool(p<ALPHA and v>0),n_groups=int(rm[greg].sum()),n_years=Yv))
		print("within-cell lead",l+1,flush=True)
	T=pd.DataFrame(rows)
	T.to_csv(OD + "within_site_sedi.csv",index=False)
	print(T.pivot_table(index="region",columns="lead",values="value").round(2).to_string())
