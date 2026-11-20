import numpy as np
import pandas as pd
import xarray as xr
import pyarrow.dataset as ds
import os
import sys
from coracle_utils import *

#Verification counts of the provided forecast DHW (monthly max) against observed CoralTemp DHW
#(22_obs_dhw_pixels.py) for all initializations of one year, per MEOW ecoregion, lead month and
#ensemble (fixed 25-member subsample "m25" = members 0-24; all 51 members "m51" from 2017):
# - cell level, thresholds 4/8: n, observed/forecast "yes" (>= 50% of members), hits, misses, false
#   alarms, Brier sums for forecast probability, persistence and climatology, persistence contingency
# - continuous DHW: sums for the correlation of ensemble-mean (and persistence) with observed DHW
# - per member: number of cells exceeding 4/8 (regional % of cells per member)
# - m25: histograms of forecast and climatological probabilities for cells with/without exceedance, per
#   region (ROC areas, 32_dhw_roc.py)
#Only target months up to HINDCAST_END (coracle_utils; 2026-04, before the 2026/27 El Nino) are verified.
#Usage: python 23_hindcast_counts.py <year> [fit=l5yo] (fit=l5yo: leave-5-years-out bias adjustment, outputs in OUT_DIR/skill/l5yo/)

year=int(sys.argv[1])
fit=fit_arg(sys.argv[2:])
DDIR=dhw_dir(fit)
SD=OUT_DIR + "skill/" + skill_sub(fit)
thresholds=[4,8]
inits=pd.period_range(str(year) + "-01",str(year) + "-12",freq="M")

#Observations, persistence and climatology for all parts
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc") for p in range(1,9)],dim="coord_id").load()
ids=O.coord_id.values
P=pd.read_csv("data/pixel_map.csv").set_index("coord_id").loc[ids]
eco_names,eco=np.unique(P.ECOREGION.values,return_inverse=True)
neco=len(eco_names)
os.makedirs(SD,exist_ok=True)
pd.DataFrame({"eco":np.arange(neco),"ECOREGION":eco_names}).to_csv(SD + "ecoregion_codes.csv",index=False)
available=set(f.split("=")[1] for f in os.listdir(DDIR))
obs_months=pd.DatetimeIndex(O.month.values).to_period("M")

def esum(w,mask):
	"""Sum of w over cells in each ecoregion (cells where mask)."""
	return np.bincount(eco[mask],weights=w[mask].astype(float),minlength=neco)

rows=[]
mrows=[]
hrows=[]
#Probability histograms for ROC areas (per region of the forecast products): forecast probability in steps of
#1/nmem, climatological probability in 50 bins; counts of cells with/without observed exceedance
reg_names,reg=np.unique(P.region.values,return_inverse=True)
nreg=len(reg_names)
cbins=np.linspace(0,1,51)
def hist(prob_bin,nbin,ob,valid):
	"""Counts (region, bin) of cells with (pos) and without (neg) observed exceedance."""
	k=reg[valid]*nbin+prob_bin[valid]
	pos=np.bincount(k[ob[valid]],minlength=nreg*nbin).reshape(nreg,nbin)
	neg=np.bincount(k[~ob[valid]],minlength=nreg*nbin).reshape(nreg,nbin)
	return pos,neg
for init in inits:
	if init.strftime("%Y-%m") not in available:
		continue
	F=ds.dataset(DDIR + "initialization=" + init.strftime("%Y-%m")).to_table(
		columns=["coord_id","member","lead_month","dhw"]).to_pandas()
	members=np.sort(F.member.unique())
	cols=np.searchsorted(ids,F.coord_id.values)
	keep=(cols<len(ids))
	keep[keep]=ids[cols[keep]]==F.coord_id.values[keep]
	A=np.full((len(members),7,len(ids)),np.nan,dtype=np.float32)
	A[np.searchsorted(members,F.member.values[keep]),F.lead_month.values[keep]-1,cols[keep]]=F.dhw.values[keep]
	del F
	pers_all=O.pers.sel(init=init.to_timestamp()).values
	for l in range(7):
		target=init+l
		if target not in obs_months or target>HINDCAST_END:
			continue
		o=O.obs.sel(month=target.to_timestamp()).values
		pers=pers_all[l]
		for ens,mem in [("m25",members<=24),("m51",np.ones(len(members),bool))]:
			if ens=="m51" and len(members)<51:
				continue
			f=A[mem,l]
			valid=np.isfinite(o)&np.isfinite(pers)&np.isfinite(f).all(0)
			fm=np.nanmean(f,axis=0)
			base=dict(init=init.to_timestamp(),lead_month=l+1,target=target.to_timestamp(),ens=ens,nmem=int(mem.sum()))
			cont={"n":esum(np.ones(len(ids)),valid),"sx":esum(fm,valid),"sy":esum(o,valid),"sxx":esum(fm**2,valid),
				"syy":esum(o**2,valid),"sxy":esum(fm*o,valid),"spx":esum(pers,valid),"spxx":esum(pers**2,valid),"spxy":esum(pers*o,valid)}
			for t in thresholds:
				prob=(f>=t).mean(0)
				yes=prob>=0.5
				ob=o>=t
				py=pers>=t
				c=O["clim" + str(t)].sel(calmonth=target.month).values
				d=dict(base,threshold=t,eco=np.arange(neco),**cont,
					obs_yes=esum(ob,valid),fc_yes=esum(yes,valid),hits=esum(yes&ob,valid),misses=esum(~yes&ob,valid),
					fa=esum(yes&~ob,valid),bs_f=esum((prob-ob.astype(float))**2,valid),bs_p=esum((py.astype(float)-ob)**2,valid),
					bs_c=esum((np.nan_to_num(c)-ob.astype(float))**2,valid),p_yes=esum(py,valid),p_hits=esum(py&ob,valid),
					p_fa=esum(py&~ob,valid),p_misses=esum(~py&ob,valid))
				rows.append(pd.DataFrame(d))
				if ens=="m25":
					nb=f.shape[0]+1
					for src,pb,nbin in [("fc",np.rint(prob*f.shape[0]).astype(int),nb),
							("clim",np.clip(np.digitize(np.nan_to_num(c),cbins)-1,0,49),50)]:
						pos,neg=hist(pb,nbin,ob,valid)
						hrows.append(pd.DataFrame({"init":base["init"],"lead_month":l+1,"target":base["target"],"threshold":t,
							"source":src,"region":np.repeat(reg_names,nbin),"bin":np.tile(np.arange(nbin),nreg),
							"pos":pos.ravel(),"neg":neg.ravel()}).query("pos>0 or neg>0"))
				#Per member: cells exceeding the threshold
				ex=np.stack([esum(f[k]>=t,valid) for k in range(f.shape[0])])
				mrows.append(pd.DataFrame({"init":base["init"],"lead_month":l+1,"ens":ens,"threshold":t,
					"member":np.repeat(members[mem],neco),"eco":np.tile(np.arange(neco),f.shape[0]),"fc_count":ex.ravel()}))
	print(init.strftime("%Y-%m") + " done (" + str(len(members)) + " members)")

pd.concat(rows).to_parquet(SD + "counts_" + str(year) + ".parquet",index=False)
pd.concat(mrows).to_parquet(SD + "member_counts_" + str(year) + ".parquet",index=False)
pd.concat(hrows).to_parquet(SD + "roc_hist_" + str(year) + ".parquet",index=False)
print("Saved counts for " + str(year))
