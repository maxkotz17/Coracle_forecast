import numpy as np
import pandas as pd
import sys
from coracle_utils import product_arg
import os
from impact import threshold_arg,drop_excluded,regions_reaching,Impact,heat_driven_obs
from skillplots import leads

#Per-survey bleaching forecasts of the hindcast validation (input of 75): for every validation survey and lead (0 =
#observed DHW, 1-7 = forecast members 0-24) the 1000 realisations (hindcast member x impact-parameter draw around the
#leave-one-year-out parameters of the survey's year; regional models of <spec>, impact.py; zero-DHW baseline) give
#p = fraction of realisations >= threshold (yes/no rules: 50% and the tuned k of 41) and s = mean predicted heat-driven
#bleaching (continuous score for ROC areas and the timing tests). Target (user 2026-11-03): observed HEAT-DRIVEN bleaching
#obs_adj (observed minus the zero-DHW baseline of the province model, impact.heat_driven_obs; y = obs_adj >= threshold),
#consistent with the heat-driven forecast; total observed bleaching kept as obs. Random draws as before (rng(1): coracle_v1 draws
#first, then the regional draws), so the realisations are identical to 41.
#(Cleanup 2026-11-02: the exploratory probabilistic scores, DHW part and figures of this script were dropped; see git
#history.)
#Usage: python 47_probabilistic_skill.py <spec> [t<N>] -> model_outputs/<spec>/[t<N>/]survey_prob.parquet

#DHW product (user 2026-11-20): argument l5yo -> leave-5-years-out bias-adjusted hindcast DHW (103 fit=l5yo,
#data/bleach_validation/l5yo/), outputs in model_outputs/<spec>/l5yo/[t<N>/]; impact models, k and climatology leave-one-year-out as before
SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
THR,TSUB=threshold_arg(sys.argv[2:])
PROD,PSUB=product_arg(sys.argv[2:])
OUT="model_outputs/" + SPEC + "/" + PSUB + TSUB
os.makedirs(OUT,exist_ok=True)
N_REAL=1000
nmem=25
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]

D="data/bleach_validation/"
S=drop_excluded(pd.read_csv(D + "surveys_v2.csv",low_memory=False).merge(pd.read_csv(D + "survey_clim_dhw_v2.csv"),on="survey"))
#All thresholds on all surveys of provinces with a bleaching model (user 2026-11-03; before, higher thresholds only where the
#fitted response reaches them)
F=pd.read_parquet(D + PSUB + "survey_forecast_dhw_v2.parquet")
Fm=F.pivot_table(index="survey",columns=["lead_month","member"],values="dhw")
S=S[S.survey.isin(Fm.dropna().index)&S.obs_cell.notna()&S.clim_dhw.notna()].reset_index(drop=True)
Fm=Fm.loc[S.survey]
DHW={l:Fm[l].values for l in leads}
DHW[0]=S.obs_cell.values[:,None]
#Observed heat-driven bleaching (user 2026-11-03): observed minus the zero-DHW baseline of the province model (impact.py)
obs_adj=heat_driven_obs(S,SPEC)
y=obs_adj>=THR
t=pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M")
elnino=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")) for a,b in windows],axis=0)
S["region"]=S.coord_id.map(pd.read_csv("data/location_regions.csv").set_index("coord_id").region)

rng_b=np.random.default_rng(1)
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
rng_b.multivariate_normal(np.zeros(2),vcov,size=N_REAL)     #coracle_v1 draws first (keeps the realisations of 41)
IM=Impact(SPEC)
models=IM.model_of(S.coord_id.values)
eps_m=IM.draws(N_REAL,rng_b)
member_idx=np.arange(N_REAL)%nmem
prob,score={},{}
for l in [0]+list(leads):
	dhw=DHW[l][:,member_idx] if l>0 else np.broadcast_to(DHW[l],(len(S),N_REAL))
	B=IM.bleach(dhw,models,years=S.Date_Year.values,eps=eps_m)
	prob[l]=(B>=THR).mean(1)
	score[l]=B.mean(1)
pd.DataFrame({"survey":S.survey.values,"Date_Year":S.Date_Year.values,"Date_Month":S.Date_Month.values,"region":S.region.values,
	"y":y,"obs_adj":obs_adj,"obs":S.Percent_Bleached.values,"elnino":elnino,**{"p_" + str(l):prob[l] for l in [0]+list(leads)},**{"s_" + str(l):score[l] for l in [0]+list(leads)}}).to_parquet(OUT + "survey_prob.parquet",index=False)
print("Saved",OUT + "survey_prob.parquet",len(S),"surveys")
