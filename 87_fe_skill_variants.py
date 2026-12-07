import os
import sys
import numpy as np
import pandas as pd
from impact import Impact
from skillplots import leads
from skilltests import survey_scores,timing_rows,k_tuned,loyo_masks

#Robustness of the bleaching hindcast validation to how the fixed effects (FE) of the impact models are treated (user
#2026-11-05; FE models in hindcast validation are novel). Three variants, all surveys of the v2 validation sample (47), pooled
#scores as the top row of 78's skill_scores_bleaching.png (ROC area | SEDI | H | F | false alarm ratio | frequency bias; rules
#50% agreement and k tuned per coral reef province and lead, leave-one-year-out, to frequency bias 1), each forecast (lead 0 =
#observed DHW, 1-7) against the flat LOYO climatology treated the same way:
# a "raw": heat-driven forecast f(DHW) - f(0) against TOTAL observed bleaching (>= 10%)
# b "adjusted" (main, 75): heat-driven forecast against observed heat-driven bleaching (observed minus the zero-DHW baseline
#   of the full fit of the province model, impact.heat_driven_obs; y of 47)
# c "full": full FE-model prediction = heat-driven forecast + zero-DHW baseline (site + ecoregion x month + mean year FE +
#   f(0)) against TOTAL observed bleaching. Baseline from the LEAVE-ONE-YEAR-OUT fit without the survey's year (80, "site":
#   own site effect where the site was fitted in other years, else the ecoregion mean, else the province mean; year effect of
#   the target year unknown -> mean), i.e. what a forecaster could have known; added to every realisation (forecast: the
#   1000 member x parameter draws of 47; climatology: the other years' observed DHW x draws of 75).
#Continuous score = mean prediction over realisations (ROC); p = fraction of realisations >= 10% (rules). Significance as 75:
#paired year-swap permutation (1000), forecast minus climatology above the one-sided 95th percentile (ROC; SEDI also > 0).
#Inputs: 47 survey_prob.parquet, 75 clim_loyo_survey.parquet (check), 80 baseline_adjusted_targets.csv (B_site), 26 v2 forecast
#DHW, 71 survey_dhw_allyears.npz. Outputs: model_outputs/<spec>/fe_variants_skill.csv,
#figs/hindcast_validation/<spec>/skill_scores_fe_variants.png, tables/fe_variants_skill_<spec>.{tex,pdf,jpg}
#Since 2026-11-20 (user): threshold argument (t30 = bleaching >= 30%, the only threshold now shown; rule P2 = k tuned at that threshold)
#and l5yo = leave-5-years-out bias-adjusted DHW (103 fit=l5yo; 47 / 75 l5yo outputs) with the leave-one-year-out impact models.
#2026-12-06 (user): scores and tests of skilltests.py incl. the anomaly correlation; without the NW Pacific at 30% (47's sample); figure and table by 78 (bleaching30_leaveout_fe_variants).
#Usage: python 87_fe_skill_variants.py v2_mixed t30 l5yo -> model_outputs/<spec>/l5yo/t30/fe_variants_skill.csv

from impact import threshold_arg
from coracle_utils import product_arg
SPEC=next((a for a in sys.argv[1:] if not a.startswith("t") and a!="l5yo"),"v2_mixed")
THR,TSUB=threshold_arg(sys.argv[1:])
PROD,PSUB=product_arg(sys.argv[1:])
OUT="model_outputs/" + SPEC + "/" + PSUB + TSUB
N_REAL=1000
nmem=25
L=[0]+list(leads)

P=pd.read_parquet(OUT + "survey_prob.parquet")
n=len(P)
D="data/bleach_validation/"
S=pd.read_csv(D + "surveys_v2.csv",low_memory=False).set_index("survey").loc[P.survey]
Bl=pd.read_csv("model_outputs/" + SPEC + "/baseline_adjusted_targets.csv").set_index("survey").B_site.reindex(P.survey).values
assert np.isfinite(Bl).all()
yr=P.Date_Year.values
reg=P.region.values
obs=P.obs.values

#### Realisations (as 47: rng(1), coracle_v1 draws first) ####
rng_b=np.random.default_rng(1)
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
rng_b.multivariate_normal(np.zeros(2),vcov,size=N_REAL)
IM=Impact(SPEC)
models=IM.model_of(S.coord_id.values)
eps_m=IM.draws(N_REAL,rng_b)
member_idx=np.arange(N_REAL)%nmem
F=pd.read_parquet(D + PSUB + "survey_forecast_dhw_v2.parquet")
Fm=F.pivot_table(index="survey",columns=["lead_month","member"],values="dhw").loc[P.survey]
pF={v:{} for v in "abc"}
sF={v:{} for v in "abc"}
for l in L:
	dhw=Fm[l].values[:,member_idx] if l>0 else np.broadcast_to(S.obs_cell.values[:,None],(n,N_REAL))
	B=IM.bleach(dhw,models,years=yr,eps=eps_m)
	p,s=(B>=THR).mean(1),B.mean(1)
	assert np.allclose(p,P["p_" + str(l)].values) and np.allclose(s,P["s_" + str(l)].values),"realisations differ from 47"
	pF["a"][l],sF["a"][l]=p,s
	pF["b"][l],sF["b"][l]=p,s
	pF["c"][l],sF["c"][l]=((B+Bl[:,None])>=THR).mean(1),s+Bl
	print("forecast lead",l,flush=True)

#### LOYO climatology (as 75), heat-driven and + baseline ####
Z=np.load(D + "survey_dhw_allyears.npz")
pidx={(int(c),int(m)):i for i,(c,m) in enumerate(Z["pairs"])}
pi=np.array([pidx[(int(c),int(m))] for c,m in zip(S.coord_id,S.Date_Month)])
exc,excB,tot,cnt=np.zeros(n),np.zeros(n),np.zeros(n),np.zeros(n)
for j,Y in enumerate(Z["years"]):
	dhw=Z["obs"][pi,j]
	ok=np.isfinite(dhw)&(yr!=Y)
	B=IM.bleach(np.broadcast_to(dhw[ok][:,None],(ok.sum(),N_REAL)),models[ok],years=yr[ok],eps=eps_m)
	fin=np.isfinite(B)
	exc[ok]+=(B>=THR).sum(1)
	excB[ok]+=((B+Bl[ok,None])>=THR).sum(1)
	tot[ok]+=np.where(fin,B,0).sum(1)
	cnt[ok]+=fin.sum(1)
C=pd.read_parquet(OUT + "clim_loyo_survey.parquet").set_index("survey").loc[P.survey]
assert np.allclose(exc/cnt,C.p_clim.values) and np.allclose(tot/cnt,C.s_clim.values),"climatology differs from 75"
pC={"a":exc/cnt,"b":exc/cnt,"c":excB/cnt}
sC={"a":tot/cnt,"b":tot/cnt,"c":tot/cnt+Bl}
Y={"a":obs>=THR,"b":P.y.values.astype(bool),"c":obs>=THR}
print("Event rates:",{v:round(float(Y[v].mean()),3) for v in Y},flush=True)

#### Scores, year-swap tests and anomaly correlation (skilltests.py, as 75; user 2026-12-06), k tuned per variant ####
el=P.elnino.values
season=yr+((S.Latitude_Degrees.values<0)&(P.Date_Month.values>=7))
site=(S.dataset.fillna("coracle").astype(str)+"_"+S.Site_ID.astype(str)).values
LM=loyo_masks(yr)
rows=[]
for v in "abc":
	yy=Y[v]
	F_={l:(sF[v][l],pF[v][l]>=0.5,pF[v][l]>=k_tuned(pF[v][l],yy,reg,LM)) for l in L}
	rows+=survey_scores(yy,yr,{"All":np.ones(n,bool)},F_,(sC[v],pC[v]>=0.5,pC[v]>=k_tuned(pC[v],yy,reg,LM)),design="leaveout",variant=v)
	tr,_=timing_rows(reg,season,site,el,P.obs_adj.values if v=="b" else obs,{l:sF[v][l] for l in L},design="leaveout",variant=v)
	rows+=[r for r in tr if r["stratum"]=="All"]
	print("variant",v,"done",flush=True)
R=pd.DataFrame(rows)
R.to_csv(OUT + "fe_variants_skill.csv",index=False)
#Check: variant b = 75
Q=pd.read_csv(OUT + "skill_vs_clim.csv").query("stratum=='All'").set_index(["metric","lead"]).value
b=R[R.variant=="b"].set_index(["metric","lead"]).value
d=float(np.nanmax(np.abs(b-Q.reindex(b.index))))
print("Max |b - 75|:",d)
assert d<1e-9
pd.set_option("display.width",250)
print(R[R.metric.isin(["anom_corr","roc","sedi_P1","sedi_P2"])].pivot_table(index=["metric","variant"],columns="lead",values="value").round(2).to_string())
