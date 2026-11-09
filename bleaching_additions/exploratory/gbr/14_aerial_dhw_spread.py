import os
import sys
import numpy as np
import pandas as pd
import xarray as xr

#Plan Stage 1b: DHW heterogeneity within each aerial reef. For every aerial observation (04), observed CoralTemp
#monthly maximum DHW in the survey month (22's obs_dhw_monthly, as 05) at every CoralTemp cell the reef outline
#intersects (13: data/aerial_footprint_cells.csv, via the forecast location in that cell): DHW at the cell used for the
#observation (05), min / max / mean over cells and outline-area-weighted mean.
#Output: data/aerial_dhw_spread.csv. Run on the HPC from inside gbr_external/ after copying data/aerial_footprint_cells.csv
#and data/coracle_additions_surveys.csv there; copy the output back.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"../../..")
from coracle_utils import PIXEL_DIR

O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")
months=pd.DatetimeIndex(O.month.values).to_period("M")
V=O.values
cidx=O.get_index("coord_id")

S=pd.read_csv("../../data/gbr/coracle_additions_surveys.csv")
S=S[S.survey_type=="aerial"][["Site_ID","source_id","coord_id","Date_Year","Date_Month"]]
C=pd.read_csv("data/aerial_footprint_cells.csv").dropna(subset=["coord_id"])
D=S.merge(C,on="Site_ID")
it=months.get_indexer(pd.PeriodIndex.from_fields(year=D.Date_Year.astype(int),month=D.Date_Month.astype(int),freq="M"))
ic=cidx.get_indexer(D.coord_id_y.astype(int))
ok=(it>=0)&(ic>=0)
D["dhw"]=np.nan
D.loc[ok,"dhw"]=V[it[ok],ic[ok]]
D["w"]=D.frac_outline*D.dhw.notna()
D["wd"]=D.w*D.dhw.fillna(0)
it0=months.get_indexer(pd.PeriodIndex.from_fields(year=S.Date_Year.astype(int),month=S.Date_Month.astype(int),freq="M"))
ic0=cidx.get_indexer(S.coord_id)
used=np.where((it0>=0)&(ic0>=0),V[np.maximum(it0,0),np.maximum(ic0,0)],np.nan)
out=D.groupby("source_id").agg(Site_ID=("Site_ID","first"),n_cells=("dhw","count"),dhw_min=("dhw","min"),dhw_max=("dhw","max"),
	dhw_mean=("dhw","mean"),w=("w","sum"),wd=("wd","sum"))
out["dhw_wmean"]=out.wd/out.w
out=out.drop(columns=["w","wd"])
out=S[["source_id","Date_Year","Date_Month"]].assign(dhw_used=used).merge(out.reset_index(),on="source_id",how="left")
out["dhw_range"]=out.dhw_max-out.dhw_min
out.to_csv("data/aerial_dhw_spread.csv",index=False)
print(out[["dhw_used","dhw_wmean","dhw_range","n_cells"]].describe(percentiles=[0.5,0.75,0.9,0.95]).round(2).to_string())
