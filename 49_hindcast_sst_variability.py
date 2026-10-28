import sys
import time
import numpy as np
import pandas as pd
import xarray as xr
import pyarrow.dataset as ds
from coracle_utils import *

#Interannual variability of the bias-corrected hindcast SST at all forecast locations of one parquet part: monthly-mean
#SST per location, member (0-24, fixed across years as in 23) and lead month (1-7) for every initialization 1985-2023;
#per initialization calendar month, lead and member the mean and interannual SD (ddof 1) across the 39 years; then
#averaged over members (single-member SD, the counterpart of observed interannual SD). Incomplete months are dropped.
#Output: PIXEL_DIR/hindcast_sst_var_part<k>.nc (init_month 1-12, lead_month 1-7, coord_id): sd_member, mean, n_years.
#Usage: python 49_hindcast_sst_variability.py <part 1-8>   (HPC, SLURM: submission_scripts/run_49_variability.sh)

part=int(sys.argv[1])
NMEM=25
NLEAD=7
P=pd.read_csv("data/pixel_map.csv")
coords=np.sort(P.coord_id[P.part==part].values)
lookup=np.full(P.coord_id.max()+1,-1)
lookup[coords]=np.arange(len(coords))
nc=len(coords)
shape=(12,NLEAD,nc,NMEM)
S1=np.zeros(shape)
S2=np.zeros(shape)
N=np.zeros(shape,np.int32)
inits=[pd.Period(str(y) + "-" + str(m).zfill(2),"M") for y in range(1985,2024) for m in range(1,13)]
t0=time.time()
for init in inits:
	f=FORECAST_DIR + "sst/initialization=" + str(init) + "/part-0" + str(part) + ".parquet"
	#Read in record batches (low memory: 1 CPU suffices)
	nb=NLEAD*nc*NMEM
	s=np.zeros(nb)
	n=np.zeros(nb,np.int64)
	for B in ds.dataset(f).to_batches(columns=["coord_id","member","date","sst"],filter=ds.field("member")<NMEM,batch_size=4_000_000):
		ci=lookup[B.column("coord_id").to_numpy(zero_copy_only=False)]
		mem=B.column("member").to_numpy(zero_copy_only=False)
		tm=B.column("date").to_numpy(zero_copy_only=False).astype("datetime64[D]").astype("datetime64[M]").astype(np.int64)
		lm=tm-(init.year-1970)*12-(init.month-1)
		ok=(lm>=0)&(lm<NLEAD)&(ci>=0)
		key=(lm[ok]*nc+ci[ok])*NMEM+mem[ok]
		s+=np.bincount(key,weights=B.column("sst").to_numpy(zero_copy_only=False)[ok],minlength=nb)
		n+=np.bincount(key,minlength=nb)
	s=s.reshape(NLEAD,nc,NMEM)
	n=n.reshape(NLEAD,nc,NMEM)
	#Days per target month: complete months only
	ndays=np.array([(init+l).days_in_month for l in range(NLEAD)])
	full=n==ndays[:,None,None]
	x=np.where(full,s/np.maximum(n,1),0.0)
	im=init.month-1
	S1[im]+=x
	S2[im]+=x**2
	N[im]+=full
	print(init,"done",round(time.time()-t0),"s",flush=True)
with np.errstate(invalid="ignore",divide="ignore"):
	mean_m=S1/N
	sd_m=np.sqrt((S2-N*mean_m**2)/(N-1))
out=xr.Dataset({"sd_member":(("init_month","lead_month","coord_id"),np.nanmean(sd_m,axis=-1).astype(np.float32)),
	"mean":(("init_month","lead_month","coord_id"),np.nanmean(mean_m,axis=-1).astype(np.float32)),
	"n_years":(("init_month","lead_month","coord_id"),N.min(-1).astype(np.int16))},
	coords={"init_month":np.arange(1,13),"lead_month":np.arange(1,NLEAD+1),"coord_id":coords})
out.to_netcdf(PIXEL_DIR + "hindcast_sst_var_part" + str(part) + ".nc")
print("Saved hindcast_sst_var_part" + str(part) + ".nc")
