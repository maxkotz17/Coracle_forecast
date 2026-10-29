import glob
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

#Significance of the DHW >= 4 forecast skill (Fig. 1c) against random forecasts, as for bleaching (56; Jacox et al. 2022):
#the target years are shuffled (one permutation per random forecast, the same for all calendar months and leads), and
#each target month of year Y receives the forecast field (all cells) of the same calendar month and lead in the donor
#year; observations are unchanged; pairs where the donor has no forecast are dropped. Cell-level scores over all reef
#cells (as 32/40/47): ROC area of the forecast probability (members 0-24 >= 4 / 25), Brier skill score against the
#calendar-month climatological frequency (22's clim4), SEDI of the 50% rule (>= 13 of 25 members); all / El Nino /
#non-El Nino target months (windows as 24), target months up to HINDCAST_END. 1000 random forecasts.
#Inputs: 57's cell counts (OUT_DIR/skill/cell_counts/), 22's observed DHW and climatology.
#Output: OUT_DIR/skill/dhw_shuffle_significance.csv (copy to data/skill/). HPC: 10 chunks, 2 CPUs / 1 h each, then combine.

#Usage (small jobs backfill quickly): python 58_dhw_shuffle.py <chunk 0-9> (100 random forecasts each, own seed; writes
#OUT_DIR/skill/dhw_shuffle/null_<chunk>.csv and obs.csv), then python 58_dhw_shuffle.py combine (writes the output above)
import os
import sys
SH_DIR=OUT_DIR + "skill/dhw_shuffle/"
os.makedirs(SH_DIR,exist_ok=True)
if sys.argv[1]=="combine":
	obs=pd.read_csv(SH_DIR + "obs.csv")
	N=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(SH_DIR + "null_*.csv"))])
	rows=[]
	for (s_,l,m),g in N.groupby(["stratum","lead","metric"]):
		v=obs[(obs.stratum==s_)&(obs.lead==l)&(obs.metric==m)].value.iloc[0]
		nv=g.value.values
		q=np.nanquantile(nv,0.975)
		rows.append(dict(stratum=s_,lead=l,metric=m,value=v,null_median=np.nanmedian(nv),null_p975=q,n_null=len(nv),
			p_value=(np.sum(nv>=v)+1)/(np.isfinite(nv).sum()+1),significant=bool(v>q)))
	R=pd.DataFrame(rows)
	R.to_csv(OUT_DIR + "skill/dhw_shuffle_significance.csv",index=False)
	print(R.pivot_table(index=["stratum","metric"],columns="lead",values=["value","null_p975"]).round(3).to_string())
	sys.exit()
chunk=int(sys.argv[1])
NSH=100
rng=np.random.default_rng(11+chunk)
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc")[["obs","clim4"]] for p in range(1,9)],dim="coord_id")
ids=O.coord_id.values
months=pd.DatetimeIndex(O.month.values).to_period("M")
years=np.arange(1985,HINDCAST_END.year+1)
Ny,nc=len(years),len(ids)
#Observed exceedance (year, calendar month, cell); missing as -1
ob=np.full((Ny,12,nc),-1,np.int8)
for i,m in enumerate(months):
	if m.year in years and m<=HINDCAST_END:
		v=O.obs.isel(month=i).values
		ob[m.year-years[0],m.month-1]=np.where(np.isfinite(v),(v>=4).astype(np.int8),-1)
clim=O.clim4.values  #(calmonth, cell)
#Forecast counts per lead: (year, calendar month, cell) of the TARGET month; 255 missing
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

#Climatological Brier sums per (year, month) over cells with observations (reference; donor months without forecasts
#are dropped below)
bsc_static=np.zeros((Ny,12))
for yi in range(Ny):
	okm=ob[yi]>=0
	bsc_static[yi]=np.where(okm,(np.nan_to_num(clim)-np.clip(ob[yi],0,1))**2,0).sum(1)
fc_month=(C!=255).any(3)  #(lead, year, month)
mkey=(np.arange(Ny*12,dtype=np.int32).reshape(Ny,12,1)*52)

def scores(perm):
	"""Scores per lead and stratum with target year Y forecast by donor year perm[Y]."""
	out={}
	for l in range(7):
		c=C[l][perm]
		valid=(c!=255)&(ob>=0)
		#Histogram per (year, month): 26 forecast bins x observed
		key=(mkey+c.astype(np.int32)*2+ob)[valid]
		H=np.bincount(key,minlength=Ny*12*52).reshape(Ny,12,26,2)
		bsc=bsc_static*fc_month[l][perm]
		for s,m in strata.items():
			h=H[m].sum(0)
			pos,neg=h[:,1].astype(float),h[:,0].astype(float)
			auc=(pos*(np.cumsum(neg)-neg+0.5*neg)).sum()/(pos.sum()*neg.sum())
			pb=np.arange(26)/25
			bs=(pos*(pb-1)**2+neg*pb**2).sum()
			hits,misses=pos[13:].sum(),pos[:13].sum()
			fa,cn=neg[13:].sum(),neg[:13].sum()
			H_,F_=hits/(hits+misses),fa/(fa+cn)
			sedi=(np.log(F_)-np.log(H_)-np.log(1-F_)+np.log(1-H_))/(np.log(F_)+np.log(H_)+np.log(1-F_)+np.log(1-H_))
			out[(s,l+1,"roc")]=auc
			out[(s,l+1,"bss")]=1-bs/bsc[m].sum()
			out[(s,l+1,"sedi")]=sedi
	return out

obs_s=scores(np.arange(Ny))
if chunk==0:
	pd.DataFrame([dict(stratum=k[0],lead=k[1],metric=k[2],value=v) for k,v in obs_s.items()]).to_csv(SH_DIR + "obs.csv",index=False)
	print({k:round(v,3) for k,v in obs_s.items() if k[2]=="roc" and k[0]=="All"},flush=True)
rows=[]
for b in range(NSH):
	for k,v in scores(rng.permutation(Ny)).items():
		rows.append(dict(shuffle=chunk*NSH+b,stratum=k[0],lead=k[1],metric=k[2],value=v))
	if b%10==0:
		print("shuffle",b,flush=True)
pd.DataFrame(rows).to_csv(SH_DIR + "null_" + str(chunk) + ".csv",index=False)
print("Saved chunk",chunk)
