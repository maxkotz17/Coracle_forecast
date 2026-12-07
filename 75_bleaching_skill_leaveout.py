import sys
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from coracle_utils import provinces_for
from skillplots import leads,yesno_metrics
from skilltests import survey_scores,timing_rows,k_tuned,loyo_masks,pvalue,ALPHA
from impact import Impact,threshold_arg

#Bleaching hindcast skill of the leave-out test (user 2026-12-06 version; previous: legacy/75_skill_vs_climatology.py): leave-5-years-out bias-adjusted DHW,
#leave-one-year-out (LOYO) impact models, k and climatology, at the validation surveys of the provinces evaluated at the threshold (coracle_utils.provinces_for:
#>= 10% five provinces, >= 30% without the NW Pacific). Target: observed heat-driven bleaching (47: y, obs_adj).
#Climatology: for every survey the observed CoralTemp DHW (71) at its location and calendar month in every other year 1986-2025 through the 1000 realisations of 47
#(p = fraction of year x draw realisations >= threshold, s = mean predicted bleaching), its k tuned as the forecast's (per province, LOYO).
# 1 pooled scores and year-swap tests (skilltests.survey_scores), leads 1-7 and lead 0 = observed DHW; strata all / El Nino / non-El Nino / province; and the anomaly
#   correlation of province-season mean bleaching (skilltests.timing_rows) -> skill_vs_clim.csv, timing_series.csv
# 2 temporal skill: SEDI within sites over seasons (the observed number of bleached seasons of each site called from the top of the predicted mean bleaching), pooled
#   and per province, vs the seasons permuted (one order for all provinces); column clim = the all-years climatology -> within_site_sedi.csv
#Season: calendar year (northern hemisphere) or July-June labelled by its second year (southern hemisphere).
#Usage: python 75_bleaching_skill_leaveout.py <spec> [t30] (default 10%) -> model_outputs/<spec>/l5yo/[t30/]; needs 47 and 41 <spec> [t30] l5yo

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
THR,TSUB=threshold_arg(sys.argv[2:])
OUT="model_outputs/" + SPEC + "/l5yo/" + TSUB
N_REAL=1000
NPERM_S=1000
P=pd.read_parquet(OUT + "survey_prob.parquet")
S=pd.read_csv("data/bleach_validation/surveys_v2.csv",low_memory=False).set_index("survey").loc[P.survey]
n=len(P)
y=P.y.values.astype(bool)
yr=P.Date_Year.values
reg=P.region.values.astype(str)
el=P.elnino.values
PROV=provinces_for("Bleaching",THR)
assert set(reg)==set(PROV)
L=[0]+list(leads)

#### LOYO climatology through the impact model (realisations as 47: rng(1), coracle_v1 draws first) ####
rng_b=np.random.default_rng(1)
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
rng_b.multivariate_normal(np.zeros(2),vcov,size=N_REAL)
IM=Impact(SPEC)
models=IM.model_of(S.coord_id.values)
eps_m=IM.draws(N_REAL,rng_b)
Z=np.load("data/bleach_validation/survey_dhw_allyears.npz")
pidx={(int(c),int(m)):i for i,(c,m) in enumerate(Z["pairs"])}
pi=np.array([pidx[(int(c),int(m))] for c,m in zip(S.coord_id,S.Date_Month)])
exc,tot,nyr,tot_own,n_own=[np.zeros(n) for _ in range(5)]
for j,Y in enumerate(Z["years"]):
	dhw=Z["obs"][pi,j]
	ok=np.isfinite(dhw)
	B=IM.bleach(np.broadcast_to(dhw[ok][:,None],(ok.sum(),N_REAL)),models[ok],years=yr[ok],eps=eps_m)
	own=yr[ok]==Y
	ix=np.flatnonzero(ok)
	exc[ix[~own]]+=(B[~own]>=THR).mean(1)
	tot[ix[~own]]+=B[~own].mean(1)
	nyr[ix[~own]]+=1
	tot_own[ix[own]]+=B[own].mean(1)
	n_own[ix[own]]+=1
p_clim,s_clim=exc/nyr,tot/nyr
s_clim_all=(tot+tot_own)/(nyr+n_own)     #all years incl. the survey's own: the same value in every year of a site (reference of test 2)
k_clim=k_tuned(p_clim,y,reg,loyo_masks(yr))
pd.DataFrame(dict(survey=P.survey.values,p_clim=p_clim,s_clim=s_clim,n_years=nyr,yes_clim=p_clim>=k_clim,yes50_clim=p_clim>=0.5)).to_parquet(OUT + "clim_loyo_survey.parquet",index=False)
print("LOYO climatology: years per survey",int(nyr.min()),"-",int(nyr.max()),"; mean p_clim",round(float(p_clim.mean()),3),flush=True)

#### 1 Pooled scores and anomaly correlation ####
K=pd.read_csv(OUT + "bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
F={l:(P["s_" + str(l)].values,P["p_" + str(l)].values>=0.5,P["p_" + str(l)].values>=K.reindex(list(zip(reg,np.full(n,l),yr))).values) for l in L}
strata={"All":np.ones(n,bool),"El Nino":el,"non-El Nino":~el,**{r:reg==r for r in PROV}}
rows=survey_scores(y,yr,strata,F,(s_clim,p_clim>=0.5,p_clim>=k_clim),design="leaveout")
season=yr+((S.Latitude_Degrees.values<0)&(P.Date_Month.values>=7))
site=(S.dataset.fillna("coracle").astype(str)+"_"+S.Site_ID.astype(str)).values
tr,RS=timing_rows(reg,season,site,el,P.obs_adj.values,{l:P["s_" + str(l)].values for l in L},design="leaveout")
RS.to_csv(OUT + "timing_series.csv",index=False)
R=pd.DataFrame(rows+tr)
R.to_csv(OUT + "skill_vs_clim.csv",index=False)
pd.set_option("display.width",250)
x=R[R.stratum.isin(["All","El Nino","non-El Nino"])&R.metric.isin(["anom_corr","roc","sedi_P1","sedi_P2","freq_bias_P2"])]
for c in ["value","clim","p_value"]:
	print(c,"\n",x.pivot_table(index=["metric","stratum"],columns="lead",values=c).round(3).to_string())

#### 2 Temporal skill at individual sites ####
SW=pd.DataFrame({"region":reg,"season":season,"site":site,"obs":P.obs_adj.values,"clim_all":s_clim_all,**{"s_" + str(l):P["s_" + str(l)].values for l in L}})
SW=SW.groupby(["region","site","season"]).mean().reset_index().sort_values(["site","season"])
SW["y"]=SW.obs>=THR
g_=SW.groupby("site").y
SW=SW[(SW.groupby("site").season.transform("nunique")>=2)&g_.transform("any")&~g_.transform("all")].reset_index(drop=True)
def site_sedi(D_,f_):
	"""Pooled within-site SEDI of scores f_ (aligned with D_, rows sorted by site); ties at the cut share the remaining calls."""
	g=pd.factorize(D_.site)[0]
	yy=D_.y.values
	key=g*1000.0+(100-f_)
	ng=np.bincount(g)
	above=rankdata(key,method="min")-1-(np.cumsum(ng)-ng)[g]
	tied=rankdata(key,method="max")-rankdata(key,method="min")+1
	w=np.clip((np.bincount(g,weights=yy)[g]-above)/tied,0,1)
	h,fa=(w*yy).sum(),(w*~yy).sum()
	return float(yesno_metrics(h,yy.sum()-h,fa,(~yy).sum()-fa)["sedi"])
#Null: a random order of the seasons, the same for all provinces (whole seasons together), each site's forecasts reassigned in that order
gs=pd.factorize(SW.site)[0]
ng=np.bincount(gs)
st=(np.cumsum(ng)-ng)[gs]
rs=pd.factorize(SW.season)[0]
prm=np.random.default_rng(16)
perm=[rankdata(gs*10.0+prm.random(rs.max()+1)[rs],method="ordinal")-1 for b in range(NPERM_S)]
rows=[]
for g in ["All"]+PROV:
	m=np.ones(len(SW),bool) if g=="All" else (SW.region==g).values
	if not m.any():
		continue
	D_=SW[m]
	ev=D_[D_.y].groupby("season").size()
	for l in L:
		fv=SW["s_" + str(l)].values
		v=site_sedi(D_,fv[m])
		p=pvalue(np.array([site_sedi(D_,fv[q][m]) for q in perm]),v,False)
		rows.append(dict(region=g,lead=l,metric="sedi_within_site",value=v,clim=site_sedi(D_,SW.clim_all.values[m]),p_value=p,significant=bool(p<ALPHA and v>0),
			n_sites=D_.site.nunique(),n_site_seasons=len(D_),n_events=int(D_.y.sum()),n_event_seasons=len(ev),max_season_share=ev.max()/ev.sum()))
T=pd.DataFrame(rows)
T.to_csv(OUT + "within_site_sedi.csv",index=False)
print("SEDI within sites\n",T.pivot_table(index="region",columns="lead",values="value").round(2).to_string())
print(T[T.lead==1][["region","n_sites","n_events","n_event_seasons","max_season_share"]].round(2).to_string(index=False))
