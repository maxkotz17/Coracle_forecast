import sys
import os
import numpy as np
import pandas as pd
import pyarrow.dataset as ds
from coracle_utils import *

#Past-only validation (user 2026-11-18): forecast DHW at the v2 validation surveys (26 v2: bleach_validation/surveys_v2.csv) from
#one expanding-window bias adjustment (Andreas: fit_2002-<end>, coracle_utils.dhw_dir), in the format of 26's
#survey_forecast_dhw_v2.parquet: for each survey and lead l = 1..7 the forecast DHW (monthly max) of the survey month from the
#initialization l - 1 months earlier, members 0-24, at the survey's forecast location. Every fit holds every initialization, so
#the training surveys (years before the start year) get forecasts from the same bias adjustment as the test surveys.
#Usage: python 103_survey_dhw_expanding.py fit=<end year> | fit=main (main = the provided product: must reproduce 26 v2's file)
#| fit=l5yo (leave-5-years-out bias adjustment, user 2026-11-20 -> OUT_DIR/bleach_validation/l5yo/survey_forecast_dhw_v2.parquet,
#read by 47 / 41 with the argument l5yo)
#Output: OUT_DIR/bleach_validation/expanding/survey_forecast_dhw_fit_2002-<end>.parquet (or _main; copy to
#data/bleach_validation/expanding/). HPC: 2 CPUs, ~15 min per fit.

fit=fit_arg(sys.argv[1:])
DDIR=dhw_dir(fit)
tag="main" if fit is None else ("v2" if fit=="l5yo" else "fit_2002-" + str(fit))
P=pd.read_csv(OUT_DIR + "bleach_validation/surveys_v2.csv",low_memory=False,usecols=["survey","coord_id","Date_Year","Date_Month"])
P=P.dropna(subset=["coord_id","Date_Year","Date_Month"])
P["target"]=pd.PeriodIndex.from_fields(year=P.Date_Year.astype(int),month=P.Date_Month.astype(int),freq="M")
P["coord_id"]=P.coord_id.astype(int)
available=set(f.split("=")[1] for f in os.listdir(DDIR))
cids=np.unique(P.coord_id.values)
by_target={t:g[["survey","coord_id"]] for t,g in P.groupby("target")}
inits=sorted({t-(l-1) for t in by_target for l in range(1,8)})
rows=[]
for init in inits:
	key=init.strftime("%Y-%m")
	need={l:by_target[init+(l-1)] for l in range(1,8) if init+(l-1) in by_target}
	if key not in available or not need:
		continue
	cc=np.unique(np.concatenate([g.coord_id.values for g in need.values()]))
	F=ds.dataset(DDIR + "initialization=" + key).to_table(columns=["coord_id","member","lead_month","dhw"],
		filter=ds.field("coord_id").isin(cc)&(ds.field("member")<=24)&ds.field("lead_month").isin(list(need))).to_pandas()
	for l,g in need.items():
		f=F[F.lead_month==l].drop(columns="lead_month")
		rows.append(g.merge(f,on="coord_id",how="left").assign(lead_month=l,init=key))
	if init.month==12:
		print("inits to",key,"done",flush=True)
F=pd.concat(rows,ignore_index=True)
od=OUT_DIR + "bleach_validation/" + ("l5yo/" if fit=="l5yo" else "expanding/")
os.makedirs(od,exist_ok=True)
F.to_parquet(od + "survey_forecast_dhw_" + tag + ".parquet",index=False)
n7=(F.dropna(subset=["dhw"]).groupby("survey").lead_month.nunique()==7).sum()
print("Saved",od + "survey_forecast_dhw_" + tag + ".parquet",":",len(P),"surveys,",int(n7),"with forecasts at all leads")
