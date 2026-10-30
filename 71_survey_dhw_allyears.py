import numpy as np
import pandas as pd
import xarray as xr
import pyarrow.dataset as ds
import os
from coracle_utils import *

#Random-year significance test (test B, user 2026-10-30): forecast DHW at every surveyed location and calendar month for
#every hindcast target year 1986-2025 and lead 1-7 (provided forecast DHW, monthly max, members 0-24; init = target
#month - (lead - 1)), and the observed CoralTemp DHW of the same location, calendar month and year (lead 0). Pairs =
#unique (forecast location, calendar month) of the v2 validation surveys (26 v2: surveys_v2.csv).
#Output: OUT_DIR/bleach_validation/survey_dhw_allyears.npz: pairs (n x 2: coord_id, month), years (40), fc (n x 40 x 7 x 25,
#float32, leads 1-7), obs (n x 40). Run on the HPC after 26 v2 (8 CPUs, ~15 min).

V=OUT_DIR + "bleach_validation/"
S=pd.read_csv(V + "surveys_v2.csv",low_memory=False,usecols=["coord_id","Date_Month"])[["coord_id","Date_Month"]].dropna()
pairs=S.drop_duplicates().astype(int).sort_values(["coord_id","Date_Month"]).values
pidx={(c,m):i for i,(c,m) in enumerate(pairs)}
years=np.arange(1986,2026)
nmem=25
fc=np.full((len(pairs),len(years),7,nmem),np.nan,dtype=np.float32)
cids=np.unique(pairs[:,0])
months_of={c:set() for c in cids}
for c,m in pairs:
	months_of[c].add(m)
print("Pairs:",len(pairs),"; locations:",len(cids),flush=True)

available=sorted(f.split("=")[1] for f in os.listdir(FORECAST_DIR + "dhw"))
for key in available:
	init=pd.Period(key,"M")
	targets={l:init+(l-1) for l in range(1,8)}
	if not any(years[0]<=t.year<=years[-1] for t in targets.values()):
		continue
	F=ds.dataset(FORECAST_DIR + "dhw/initialization=" + key).to_table(columns=["coord_id","member","lead_month","dhw"],
		filter=ds.field("coord_id").isin(cids)&(ds.field("member")<nmem)).to_pandas()
	for l,t in targets.items():
		if not years[0]<=t.year<=years[-1]:
			continue
		g=F[F.lead_month==l]
		g=g[[t.month in months_of[c] for c in g.coord_id.values]]
		if not len(g):
			continue
		pi=np.array([pidx[(c,t.month)] for c in g.coord_id.values])
		fc[pi,t.year-years[0],l-1,g.member.values]=g.dhw.values
	print("init",key,"done",flush=True)

#Observed DHW (monthly max at the forecast location)
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")
months=pd.DatetimeIndex(O.month.values).to_period("M")
ic=O.get_index("coord_id").get_indexer(pairs[:,0])
obs=np.full((len(pairs),len(years)),np.nan,dtype=np.float32)
for j,yv in enumerate(years):
	it=months.get_indexer(pd.PeriodIndex.from_fields(year=np.full(len(pairs),yv),month=pairs[:,1],freq="M"))
	ok=(it>=0)&(ic>=0)
	obs[ok,j]=O.values[it[ok],ic[ok]]
np.savez_compressed(V + "survey_dhw_allyears.npz",pairs=pairs,years=years,fc=fc,obs=obs)
print("Saved",V + "survey_dhw_allyears.npz","; forecast missing share:",float(np.isnan(fc).mean()),"; obs missing share:",float(np.isnan(obs).mean()))
