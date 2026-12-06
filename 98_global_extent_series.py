import numpy as np
import pandas as pd
import xarray as xr
import glob
from coracle_utils import *

#Figure 1a (user 2026-12-06; replaces 24's global_pct_by_init and 98_global_pct_recent): % of coral reef AREA (Allen Coral Atlas Coral/Algae, forecast locations
#of the five provinces) with forecast DHW >= 4 / 8 (at least 13 of members 0-24, the 50% rule; static bias adjustment of the forecasts, 57's counts) and with observed
#exceedance (22), for every initialisation since 1985 and lead 1-7, including target months not yet observed (obs_pct NaN).
#fc_cells / obs_cells: the same with every cell counted equally.
#Usage: python 98_global_extent_series.py (HPC, 4 CPUs, ~5 min; after 57 for the current year and 22) -> OUT_DIR/skill/global_extent_by_init.csv (copy to data/skill/)

D=OUT_DIR + "skill/"
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs.load() for p in range(1,9)],dim="coord_id")
ids=O.coord_id.values
reg=pd.read_csv("data/pixel_map.csv").set_index("coord_id").region.reindex(ids).values
sel=forecast_cells(ids,reg)
w=reef_weights(ids)
X={pd.Period(pd.Timestamp(m),"M"):O.sel(month=m).values for m in O.month.values}
rows=[]
for t in (4,8):
	for f in sorted(glob.glob(D + "cell_counts/cell_counts" + str(t) + "_*.npz")):
		Z=np.load(f)
		assert (Z["coord_id"]==ids).all()
		for init,C in zip(Z["inits"],Z["counts"]):
			for l in range(7):
				target=pd.Period(init,"M")+l
				o=X.get(target)
				v=sel&(C[l]!=255)&(np.isfinite(o) if o is not None else True)
				if not v.any():
					continue
				a=w[v]/w[v].sum()
				rows.append(dict(init=pd.Period(init,"M").to_timestamp(),lead_month=l+1,target=target.to_timestamp(),threshold=t,n=int(v.sum()),area_km2=w[v].sum(),
					fc_pct=100*a@(C[l][v]>=13),obs_pct=100*a@(o[v]>=t) if o is not None else np.nan,
					fc_cells=100*(C[l][v]>=13).mean(),obs_cells=100*(o[v]>=t).mean() if o is not None else np.nan))
	print(t,"done",flush=True)
R=pd.DataFrame(rows)
R.to_csv(D + "global_extent_by_init.csv",index=False)
print("Saved",len(R),"rows; cells",R.n.min(),"-",R.n.max(),"; observed to",R.dropna(subset=["obs_pct"]).target.max().date())
