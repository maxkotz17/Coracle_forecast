import sys
from coracle_utils import product_arg
import numpy as np
import pandas as pd
from multiprocessing import Pool
from scipy.stats import rankdata
from skillplots import leads,yesno_metrics,bleach_regions
from impact import Impact,threshold_arg

#Bleaching skill against the climatological reference (user 2026-11-01; replaces the random-year / shuffle nulls of
#56/72 as the main significance test, standard WMO-style reference). Climatology = flat leave-one-year-out (LOYO)
#climatology through the impact model: for every survey the observed CoralTemp DHW (71) at its location and calendar
#month in each other year 1986-2025 (own survey year left out), each run through the 1000 realisations of 47 (impact
#parameter draws around the leave-one-year-out parameters of the survey's own year), so p_clim = fraction of
#(year x draw) realisations >= threshold and the continuous score = mean predicted heat-driven bleaching.
#Target (user 2026-11-03): observed heat-driven bleaching of 47 (survey_prob: y, obs_adj; zero-DHW baseline of the
#province model removed), also for the timing and within-site tests.
#Three tests, each forecast (leads 1-7) and observed DHW (lead 0) against the climatology:
# 1 pooled: ROC area (continuous score), Brier skill score (p vs p_clim) and SEDI of the 50% rule (P1) and of the
#   regionally tuned k (P2; forecast: 41's LOYO k; climatology: k tuned the same way on p_clim), strata all / El Nino /
#   non-El Nino / coral reef province / region x El Nino -> skill_vs_clim.csv; also hit rate, false alarm rate / ratio and
#   frequency bias of both rules (metric_P1 / _P2, forecast and climatology, no test; SI figure 78)
# 2 timing (default threshold only; threshold-free): anomaly correlation of region-season mean % bleached, observed vs
#   predicted, over the SAME surveys (survey-matched, so changes in which sites are surveyed affect both); surveys
#   averaged to site-seasons, within-site anomalies (sites surveyed in >= 2 seasons; minus the site's own mean, as the
#   site fixed effects of the impact model), averaged per region-season (>= 10 surveys); per region and pooled over
#   regions (region means removed) -> timing_anomcorr.csv, timing_series.csv. Reference: zero correlation (the
#   climatology carries no year-specific information; its LOYO version is even anti-correlated with the anomalies, since
#   leaving out a hot year lowers that year's climatology, e.g. r = -0.58 in the Caribbean, so it is reported (column
#   clim) but not used as the paired reference); null = predicted series permuted across seasons within each region
# 3 site level within a season: ROC area over pairs of surveys in the same region-season only (where reefs bleach,
#   given the year), and SEDI when the observed number of bleached surveys of each region-season is called yes from the
#   top of the score (frequency bias 1 within every region-season, so only WHICH reefs bleach is scored; contingency
#   pooled over region-seasons with both outcomes), strata as 1 -> within_season_roc.csv (metric column)
# 4 timing at individual sites: SEDI within sites over seasons, against zero -> within_site_sedi.csv (details at the code)
#Season: calendar year (northern hemisphere) or July-June labelled by its second year (southern hemisphere, so the
#austral summer peak falls in one season); the season year is the unit for the timing and within-season tests.
#Significance: paired year-swap permutation (as 73; DelSole & Tippett 2014): 1000 permutations each swap the forecast
#and climatological values in a random half of the years (whole years together, shared by all strata and leads);
#significant = forecast-minus-climatology difference (BSS: the BSS itself) above the 95th percentile of the permuted
#differences (test 2: see above). 95% intervals by resampling years (500).
#Inputs: 47's survey_prob.parquet, 41's bleaching_agreement_k_regional.csv, data/bleach_validation/survey_dhw_allyears.npz
#(71). Outputs in model_outputs/<spec>/[t<N>/], plus clim_loyo_survey.parquet (per-survey climatology).
#Usage: python 75_skill_vs_climatology.py <spec> [t<N>]

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
THR,TSUB=threshold_arg(sys.argv[2:])
#DHW product (user 2026-11-20): argument l5yo -> leave-5-years-out bias-adjusted hindcast DHW (103 fit=l5yo,
#data/bleach_validation/l5yo/), outputs in model_outputs/<spec>/l5yo/[t<N>/]; impact models, k and climatology leave-one-year-out as before
PROD,PSUB=product_arg(sys.argv[2:])
OUT="model_outputs/" + SPEC + "/" + PSUB + TSUB
NPERM=1000
QQ=0.95     #one-sided test at 5% (user 2026-11-01; was the 97.5th percentile)
NBOOT=500
N_REAL=1000
NCPU=8
P=pd.read_parquet(OUT + "survey_prob.parquet")
S=pd.read_csv("data/bleach_validation/surveys_v2.csv",low_memory=False).set_index("survey").loc[P.survey]
n=len(P)
y=P.y.values.astype(bool)
yr=P.Date_Year.values
reg=P.region.values
el=P.elnino.values
L=[0]+list(leads)

#### LOYO climatology through the impact model (realisations as 47/72: rng(1), coracle_v1 draws first) ####
rng_b=np.random.default_rng(1)
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index].values
rng_b.multivariate_normal(np.zeros(2),vcov,size=N_REAL)
IM=Impact(SPEC)
models=IM.model_of(S.coord_id.values)
eps_m=IM.draws(N_REAL,rng_b)
Z=np.load("data/bleach_validation/survey_dhw_allyears.npz")
years=Z["years"]
pidx={(int(c),int(m)):i for i,(c,m) in enumerate(Z["pairs"])}
pi=np.array([pidx[(int(c),int(m))] for c,m in zip(S.coord_id,S.Date_Month)])
exc,tot,cnt,nyr=np.zeros(n),np.zeros(n),np.zeros(n),np.zeros(n)
tot_own,cnt_own=np.zeros(n),np.zeros(n)     #own survey year: only for the all-years climatology of the within-site test
for j,Y in enumerate(years):
	dhw=Z["obs"][pi,j]
	ok=np.isfinite(dhw)&(yr!=Y)
	B=IM.bleach(np.broadcast_to(dhw[ok][:,None],(ok.sum(),N_REAL)),models[ok],years=yr[ok],eps=eps_m)
	fin=np.isfinite(B)
	exc[ok]+=(B>=THR).sum(1)
	tot[ok]+=np.where(fin,B,0).sum(1)
	cnt[ok]+=fin.sum(1)
	nyr[ok]+=1
	own=np.isfinite(dhw)&(yr==Y)
	if own.any():
		B=IM.bleach(np.broadcast_to(dhw[own][:,None],(own.sum(),N_REAL)),models[own],years=yr[own],eps=eps_m)
		fin=np.isfinite(B)
		tot_own[own]+=np.where(fin,B,0).sum(1)
		cnt_own[own]+=fin.sum(1)
p_clim=exc/cnt
s_clim=tot/cnt
#All-years climatology (incl. the survey's own year): one value per location and calendar month, the same in every year,
#so it carries no information leak within a site; reference of the within-site test 4 (LOYO would rank event years last)
s_clim_all=(tot+tot_own)/(cnt+cnt_own)
pd.DataFrame(dict(survey=P.survey.values,p_clim=p_clim,s_clim=s_clim,n_years=nyr)).to_parquet(OUT + "clim_loyo_survey.parquet",index=False)
print("LOYO climatology: years per survey",int(nyr.min()),"-",int(nyr.max()),"; mean p_clim",round(float(p_clim.mean()),3),flush=True)

#### Yes/no rules: 50% (P1) and regionally tuned k (P2), LOYO per region and held-out year (as 41) ####
#k tuned at 10% for every threshold (user 2026-11-03: one consistent rule for the 10% and 30% products, nested by
#construction); the climatology's k is tuned the same way on its own 10% probabilities
OUT10="model_outputs/" + SPEC + "/" + PSUB
K=pd.read_csv(OUT10 + "bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
kgrid=np.round(np.arange(0.01,1.0001,0.01),2)
def tune_k(p,yy):
	k=np.full(n,0.5)
	for g in np.unique(reg):
		gi=reg==g
		for Y in np.unique(yr[gi]):
			tr=gi&(yr!=Y)
			if yy[tr].sum()>0:
				fb=np.array([(p[tr]>=kk).sum() for kk in kgrid])/yy[tr].sum()
				k[gi&(yr==Y)]=kgrid[np.argmin(np.abs(fb-1))]
	return k
if TSUB:
	P10=pd.read_parquet(OUT10 + "survey_prob.parquet").set_index("survey").loc[P.survey]
	C10=pd.read_parquet(OUT10 + "clim_loyo_survey.parquet").set_index("survey").loc[P.survey]
	k_clim=tune_k(C10.p_clim.values,P10.y.values.astype(bool))
else:
	k_clim=tune_k(p_clim,y)
pF={l:P["p_" + str(l)].values for l in L}
sF={l:P["s_" + str(l)].values for l in L}
yes1F={l:pF[l]>=0.5 for l in L}
yes2F={l:pF[l]>=K.reindex(list(zip(reg,np.full(n,l),yr))).values for l in L}
yes1C,yes2C=p_clim>=0.5,p_clim>=k_clim
#Nested k (P3, user 2026-11-05; thresholds above 10% only, otherwise = P2): yes where p >= the k tuned at THIS threshold (41 t<N>,
#LOYO) AND yes at 10% with the 10% k; climatology: its own k tuned at this threshold AND its 10% k rule
if TSUB:
	K3=pd.read_csv(OUT + "bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
	k_clim10=tune_k(C10.p_clim.values,P10.y.values.astype(bool))
	yes10F={l:P10["p_" + str(l)].values>=K.reindex(list(zip(reg,np.full(n,l),yr))).values for l in L}
	yes3F={l:(pF[l]>=K3.reindex(list(zip(reg,np.full(n,l),yr))).values)&yes10F[l] for l in L}
	yes3C=(p_clim>=tune_k(p_clim,y))&(C10.p_clim.values>=k_clim10)
else:
	yes3F,yes3C=yes2F,yes2C

strata={"All":np.ones(n,bool),"El Nino":el,"non-El Nino":~el}
strata.update({r:reg==r for r in bleach_regions if (reg==r).any()})
strata.update({r + "|El Nino":(reg==r)&el for r in bleach_regions if ((reg==r)&el).any()})
uyears,year_idx=np.unique(yr,return_inverse=True)
rng=np.random.default_rng(13)
flips=rng.random((NPERM,len(uyears)))<0.5
boots=np.stack([np.bincount(rng.integers(0,len(uyears),len(uyears)),minlength=len(uyears)) for i in range(NBOOT)])

def auc(score,yy):
	r=rankdata(score)
	npos=yy.sum()
	return (r[yy].sum()-npos*(npos+1)/2)/(npos*(len(yy)-npos))
EXTRA=["hit_rate","false_alarm_rate","false_alarm_ratio","freq_bias"]     #reported without test (SI figure 78)
def yesno(yes,yy,w):
	return {k:float(v) for k,v in yesno_metrics((w*(yes&yy)).sum(),(w*(~yes&yy)).sum(),(w*(yes&~yy)).sum(),(w*(~yes&~yy)).sum()).items()}
def sedi(yes,yy,w):
	return yesno(yes,yy,w)["sedi"]
def pooled(m,s,p,y1,y2,y3,w=None):
	"""ROC, Brier, SEDI P1/P2 of one score set on stratum m (w: survey weights = year multiplicities)."""
	yy=y[m]
	if w is None:
		roc,w=auc(s[m],yy),np.ones(m.sum())
	else:
		idx=np.repeat(np.arange(m.sum()),w.astype(int))
		roc=auc(s[m][idx],yy[idx])
	r1,r2,r3=yesno(y1[m],yy,w),yesno(y2[m],yy,w),yesno(y3[m],yy,w)
	return dict(roc=roc,brier=(w*(yy-p[m])**2).sum()/w.sum(),sedi_P1=r1["sedi"],sedi_P2=r2["sedi"],sedi_P3=r3["sedi"],
		**{k + "_P1":r1[k] for k in EXTRA},**{k + "_P2":r2[k] for k in EXTRA},**{k + "_P3":r3[k] for k in EXTRA})
def compare(f,c):
	return dict(roc=f["roc"]-c["roc"],bss=1-f["brier"]/c["brier"],sedi_P1=f["sedi_P1"]-c["sedi_P1"],sedi_P2=f["sedi_P2"]-c["sedi_P2"],
		sedi_P3=f["sedi_P3"]-c["sedi_P3"])

def pooled_lead(l):
	rows=[]
	for s_,m in strata.items():
		yy=y[m]
		if yy.all() or not yy.any():
			continue
		F,C=(sF[l],pF[l],yes1F[l],yes2F[l],yes3F[l]),(s_clim,p_clim,yes1C,yes2C,yes3C)
		vf,vc=pooled(m,*F),pooled(m,*C)
		obs=compare(vf,vc)
		null={k:[] for k in obs}
		for b in range(NPERM):
			sw=flips[b][year_idx]
			a=tuple(np.where(sw,xc,xf) for xf,xc in zip(F,C))
			c=tuple(np.where(sw,xf,xc) for xf,xc in zip(F,C))
			for k,v in compare(pooled(m,*a),pooled(m,*c)).items():
				null[k].append(v)
		bf,bc,bd=[],[],[]
		for b in range(NBOOT):
			w=boots[b][year_idx[m]]
			if not (w*yy).any() or not (w*~yy).any():
				continue
			f_,c_=pooled(m,*F,w=w),pooled(m,*C,w=w)
			bf.append(f_)
			bc.append(c_)
			bd.append(compare(f_,c_))
		for k,v in obs.items():
			nv=np.array(null[k])
			q=np.nanquantile(nv,QQ)
			dd=np.array([d[k] for d in bd])
			base=k if k!="bss" else "brier"
			fv=[d[base] for d in bf]
			rows.append(dict(stratum=s_,lead=l,metric=k,value=vf[base] if k!="bss" else v,clim=vc[base] if k!="bss" else 0.0,
				diff=v,diff_lo=np.nanquantile(dd,0.025),diff_hi=np.nanquantile(dd,0.975),
				lo=np.nanquantile(fv,0.025) if k!="bss" else np.nanquantile(dd,0.025),
				hi=np.nanquantile(fv,0.975) if k!="bss" else np.nanquantile(dd,0.975),
				clim_lo=np.nanquantile([d[base] for d in bc],0.025) if k!="bss" else 0.0,
				clim_hi=np.nanquantile([d[base] for d in bc],0.975) if k!="bss" else 0.0,
				null_median=np.nanmedian(nv),null_q=q,p_value=(np.sum(nv>=v)+1)/(np.isfinite(nv).sum()+1),
				significant=bool(v>q)))
		for k in [e + p_ for p_ in ["_P1","_P2","_P3"] for e in EXTRA]:
			rows.append(dict(stratum=s_,lead=l,metric=k,value=vf[k],clim=vc[k],lo=np.nanquantile([d[k] for d in bf],0.025),
				hi=np.nanquantile([d[k] for d in bf],0.975),clim_lo=np.nanquantile([d[k] for d in bc],0.025),
				clim_hi=np.nanquantile([d[k] for d in bc],0.975)))
	print("pooled lead",l,"done",flush=True)
	return rows

#### Season, site and region-season groups (tests 2 and 3) ####
lat=S.Latitude_Degrees.values
season=yr+((lat<0)&(P.Date_Month.values>=7))
site=(S.dataset.fillna("coracle").astype(str)+"_"+S.Site_ID.astype(str)).values
useasons,season_idx=np.unique(season,return_inverse=True)
sflips=rng.random((NPERM,len(useasons)))<0.5
sboots=np.stack([np.bincount(rng.integers(0,len(useasons),len(useasons)),minlength=len(useasons)) for i in range(NBOOT)])
grp_codes=pd.factorize(pd.Series(reg).astype(str)+"_"+pd.Series(season).astype(str))[0]

#### 3: ROC within region-seasons (pairs within a group only), via ranks within groups ####
def group_U(score,m):
	"""Per-group Mann-Whitney U (positives above negatives) and number of pos x neg pairs, stratum m."""
	g=grp_codes[m]
	yy=y[m]
	#scores are % bleaching (0-100), so g * 1000 + score orders by group, then score; average ranks for ties
	r=rankdata(g*1000.0+score[m])
	ng=np.bincount(g,minlength=grp_codes.max()+1)
	start=np.cumsum(ng)-ng
	rw=r-start[g]
	npos=np.bincount(g,weights=yy,minlength=len(ng))
	U=np.bincount(g,weights=rw*yy,minlength=len(ng))-npos*(npos+1)/2
	return U,npos*(ng-npos)
def group_hits(score,m,codes=None):
	"""Per-group hits and false alarms when, in every group, the n_pos highest-scored surveys are called yes (frequency
	bias 1 within each group: the observed number of bleached surveys is given, the score picks WHICH surveys; ties at
	the cut share the remaining yes calls). Groups: province-seasons (default) or codes (e.g. seasons)."""
	codes=grp_codes if codes is None else codes
	g=codes[m]
	yy=y[m]
	ng=np.bincount(g,minlength=codes.max()+1)
	start=np.cumsum(ng)-ng
	key=g*1000.0+(100-score[m])     #descending score within group
	above=rankdata(key,method="min")-1-start[g]
	tied=rankdata(key,method="max")-rankdata(key,method="min")+1
	npos=np.bincount(g,weights=yy,minlength=len(ng))
	w=np.clip((npos[g]-above)/tied,0,1)
	return np.bincount(g,weights=w*yy,minlength=len(ng)),np.bincount(g,weights=w*~yy,minlength=len(ng)),npos,ng-npos
def sedi_hits(h,fa,npos,nneg):
	return float(yesno_metrics(h,npos-h,fa,nneg-fa)["sedi"])
grp_season=pd.Series(season_idx).groupby(grp_codes).first().reindex(np.arange(grp_codes.max()+1)).values
#SEDI groupings (user 2026-11-03): within province-seasons ("sedi_within_season") and within seasons over all provinces
#("sedi_within_season_global": which reefs anywhere, including which provinces, given the season's number of bleached
#surveys); groups lie within one season, so the season swap is linear in group counts
GROUPINGS=[("sedi_within_season",None,grp_season),("sedi_within_season_global",season_idx,np.arange(len(useasons)))]
def within_lead(l):
	rows=[]
	sf=sF[l]
	for s_,m in strata.items():
		for metric,codes,gseason in GROUPINGS:
			#SEDI within groups with bleached and unbleached surveys, pooled contingency over groups
			Hf,FAf,npos,nneg=group_hits(sf,m,codes)
			Hc,FAc,_,_=group_hits(s_clim,m,codes)
			mix=(npos>0)&(nneg>0)
			if mix.any():
				Hf,FAf,Hc,FAc,npos,nneg=[a*mix for a in (Hf,FAf,Hc,FAc,npos,nneg)]
				vf,vc=sedi_hits(Hf.sum(),FAf.sum(),npos.sum(),nneg.sum()),sedi_hits(Hc.sum(),FAc.sum(),npos.sum(),nneg.sum())
				SW=sflips[:,gseason].astype(float)     #groups lie within one season: swapping is linear in group counts
				NP,NN=npos.sum(),nneg.sum()
				nd=np.array([sedi_hits(*a,NP,NN)-sedi_hits(*b,NP,NN) for a,b in zip(
					zip(Hf.sum()+SW@(Hc-Hf),FAf.sum()+SW@(FAc-FAf)),zip(Hc.sum()+SW@(Hf-Hc),FAc.sum()+SW@(FAf-FAc)))])
				W=sboots[:,gseason].astype(float)
				bf=np.array([sedi_hits(*a) for a in zip(W@Hf,W@FAf,W@npos,W@nneg)])
				bc=np.array([sedi_hits(*a) for a in zip(W@Hc,W@FAc,W@npos,W@nneg)])
				q=np.nanquantile(nd,QQ)
				rows.append(dict(stratum=s_,lead=l,metric=metric,value=vf,clim=vc,diff=vf-vc,
					diff_lo=np.nanquantile(bf-bc,0.025),diff_hi=np.nanquantile(bf-bc,0.975),lo=np.nanquantile(bf,0.025),
					hi=np.nanquantile(bf,0.975),clim_lo=np.nanquantile(bc,0.025),clim_hi=np.nanquantile(bc,0.975),
					n_groups=int(mix.sum()),null_median=np.nanmedian(nd),null_q=q,
					p_value=(np.sum(nd>=vf-vc)+1)/(np.isfinite(nd).sum()+1),significant=bool(vf-vc>q)))
		Uf,pairs=group_U(sf,m)
		Uc,_=group_U(s_clim,m)
		if pairs.sum()==0:
			continue
		vf,vc=Uf.sum()/pairs.sum(),Uc.sum()/pairs.sum()
		nd=np.empty(NPERM)
		for b in range(NPERM):
			sw=sflips[b][season_idx]
			Ua,_=group_U(np.where(sw,s_clim,sf),m)
			Ub,_=group_U(np.where(sw,sf,s_clim),m)
			nd[b]=(Ua.sum()-Ub.sum())/pairs.sum()
		W=sboots[:,grp_season]     #season multiplicities per group (groups lie within one season: exact)
		bf,bc=(W@Uf)/(W@pairs),(W@Uc)/(W@pairs)
		q=np.quantile(nd,QQ)
		rows.append(dict(stratum=s_,lead=l,metric="roc_within_season",value=vf,clim=vc,diff=vf-vc,
			diff_lo=np.nanquantile(bf-bc,0.025),diff_hi=np.nanquantile(bf-bc,0.975),lo=np.nanquantile(bf,0.025),
			hi=np.nanquantile(bf,0.975),clim_lo=np.nanquantile(bc,0.025),clim_hi=np.nanquantile(bc,0.975),
			n_groups=int((pairs>0).sum()),null_median=np.median(nd),null_q=q,
			p_value=(np.sum(nd>=vf-vc)+1)/(NPERM+1),significant=bool(vf-vc>q)))
	print("within-season lead",l,"done",flush=True)
	return rows

if __name__=="__main__":
	with Pool(NCPU) as pool:
		R=pd.DataFrame(sum(pool.map(pooled_lead,L),[]))
		W_=pd.DataFrame(sum(pool.map(within_lead,L),[]))
	R.to_csv(OUT + "skill_vs_clim.csv",index=False)
	W_.to_csv(OUT + "within_season_roc.csv",index=False)
	pd.set_option("display.width",250)
	print("Pooled skill vs LOYO climatology (value, clim, significant)")
	print(R[R.lead.isin([0,1,3,5,7])].pivot_table(index=["metric","stratum"],columns="lead",values=["value","clim","significant"]).round(3).to_string())
	print("Within-season ROC")
	print(W_[W_.lead.isin([0,1,3,5,7])].pivot_table(index=["metric","stratum"],columns="lead",values=["value","clim","significant"]).round(3).to_string())

	#### 2: timing, region-season anomaly correlation of % bleached (threshold-free: default threshold run only) ####
	if TSUB=="":
		cols=["s_" + str(l) for l in L]
		D=pd.DataFrame({"region":reg,"season":season,"site":site,"obs":P.obs_adj.values,"clim":s_clim,"el":el.astype(float),
			**{c:P[c].values for c in cols}})
		while True:
			nrs=D.groupby(["region","season"]).obs.transform("size")
			nse=D.groupby("site").season.transform("nunique")
			keep=(nrs>=10)&(nse>=2)
			if keep.all():
				break
			D=D[keep]
		V=["obs","clim"]+cols
		SSn=D.groupby(["region","site","season"]).size().rename("n_surveys")
		SS=D.groupby(["region","site","season"])[V].mean()
		SS=SS-SS.groupby(level="site").transform("mean")
		RS=SS.groupby(level=["region","season"]).mean()
		RS["n_sites"]=SS.groupby(level=["region","season"]).size()
		RS["n_surveys"]=SSn.groupby(level=["region","season"]).sum()
		#El Nino province-seasons (user 2026-11-11, Figure 1d by stratum): most of the season's surveys in the El Nino windows
		RS["el_frac"]=D.groupby(["region","season"]).el.mean().reindex(RS.index)
		RS=RS.reset_index()
		RS.to_csv(OUT + "timing_series.csv",index=False)
		si=np.searchsorted(useasons,RS.season.values)
		def wcorr(a,b,w):
			a=a-np.average(a,weights=w)
			b=b-np.average(b,weights=w)
			return np.average(a*b,weights=w)/np.sqrt(np.average(a*a,weights=w)*np.average(b*b,weights=w))
		groups={r:(RS.region==r).values for r in RS.region.unique()}
		groups["All"]=np.ones(len(RS),bool)
		#Strata of the pooled score (after "All" so the earlier permutations are unchanged): same anomalies (region means over all
		#seasons removed), correlation within the El Nino / non-El Nino province-seasons, permutations within region and stratum
		groups["El Nino"]=(RS.el_frac>=0.5).values
		groups["non-El Nino"]=~groups["El Nino"]
		#Null: the predicted series permuted across seasons within each region (pooled: within every region separately)
		prm=np.random.default_rng(15)
		perms={}
		for g,m in groups.items():
			ix=np.flatnonzero(m)
			rr=RS.region.values[m]
			P_=[]
			for b in range(NPERM):
				p_=np.arange(len(ix))
				for r in np.unique(rr):
					k=np.flatnonzero(rr==r)
					p_[k]=prm.permutation(k)
				P_.append(p_)
			perms[g]=P_
		rows=[]
		for g,m in groups.items():
			#Pooled: region means removed (within-region temporal correlation)
			dm=lambda v:(v-RS.groupby("region")[v.name].transform("mean")).values if g in ("All","El Nino","non-El Nino") else v.values
			o=dm(RS.obs)[m]
			c=dm(RS.clim)[m]
			for l in L:
				f=dm(RS["s_" + str(l)])[m]
				one=np.ones(m.sum())
				rf,rc=wcorr(f,o,one),wcorr(c,o,one)
				nd=np.empty(NPERM)
				for b in range(NPERM):
					nd[b]=wcorr(f[perms[g][b]],o,one)
				bf,bc=[],[]
				for b in range(NBOOT):
					w=sboots[b][si[m]].astype(float)
					if (w>0).sum()<3:
						continue
					bf.append(wcorr(f,o,w))
					bc.append(wcorr(c,o,w))
				bf,bc=np.array(bf),np.array(bc)
				q=np.quantile(nd,QQ)
				rows.append(dict(region=g,lead=l,metric="anom_corr",value=rf,clim=rc,diff=rf,lo=np.nanquantile(bf,0.025),
					hi=np.nanquantile(bf,0.975),diff_lo=np.nanquantile(bf-bc,0.025),diff_hi=np.nanquantile(bf-bc,0.975),
					n_seasons=int(m.sum()),n_years=len(np.unique(RS.season[m])),null_median=np.median(nd),null_q=q,
					p_value=(np.sum(nd>=rf)+1)/(NPERM+1),significant=bool(rf>q)))
		T=pd.DataFrame(rows)
		T.to_csv(OUT + "timing_anomcorr.csv",index=False)
		print("Timing: region-season anomaly correlation of % bleached (value, clim, significant)")
		print(T[T.lead.isin([0,1,3,5,7])].pivot_table(index="region",columns="lead",values=["value","clim","significant"]).round(3).to_string())
		print(T[T.lead==1][["region","n_seasons","n_years"]].to_string(index=False))

	#### 4: timing at individual sites, SEDI within sites (user 2026-11-01) ####
	#Site-season mean % bleached (sites with >= 2 seasons and both outcomes); in every site the observed number of
	#bleached seasons (mean >= threshold) is called yes from the top of the predicted mean bleaching (ties share the
	#remaining calls), so only WHICH seasons is scored; contingency pooled over sites, per region and pooled. Tested
	#against zero, not the climatology (within a site it only reflects the survey months; user 2026-11-01); column clim =
	#the all-years climatology, shown for comparison (user 2026-11-03; LOYO would rank a site's event years last). Null:
	#one random reordering of the seasons per region applied to the forecasts of all its sites (the order of each
	#site's seasons follows the region's permuted order), pooled: independent per region. drop1_min/max: range of the
	#score with one season left out (robustness).
	Dw=pd.DataFrame({"region":reg,"season":season,"site":site,"obs":P.obs_adj.values,"clim_all":s_clim_all,**{"s_" + str(l):P["s_" + str(l)].values for l in L}})
	SW=Dw.groupby(["region","site","season"]).mean().reset_index().sort_values(["site","season"])
	SW["y"]=SW.obs>=THR
	def mixed_sites(D_):
		g_=D_.groupby("site").y
		return D_[(D_.groupby("site").season.transform("nunique")>=2)&g_.transform("any")&~g_.transform("all")]
	SW=mixed_sites(SW).reset_index(drop=True)
	def site_sedi(D_,f_):
		"""Pooled within-site SEDI of scores f_ (aligned with D_, rows sorted by site)."""
		g_=pd.factorize(D_.site)[0]
		yy=D_.y.values
		key=g_*1000.0+(100-f_)
		ng=np.bincount(g_)
		start=np.cumsum(ng)-ng
		above=rankdata(key,method="min")-1-start[g_]
		tied=rankdata(key,method="max")-rankdata(key,method="min")+1
		w=np.clip((np.bincount(g_,weights=yy)[g_]-above)/tied,0,1)
		h,fa=(w*yy).sum(),(w*~yy).sum()
		return float(yesno_metrics(h,yy.sum()-h,fa,(~yy).sum()-fa)["sedi"])
	#Permuted scores: per permutation a random key per (region, season); each site's forecasts are reassigned in the
	#order of the keys of its seasons
	gs_=pd.factorize(SW.site)[0]
	ng_=np.bincount(gs_)
	st_=(np.cumsum(ng_)-ng_)[gs_]
	rs_codes=pd.factorize(SW.region.astype(str)+"_"+SW.season.astype(str))[0]
	prm=np.random.default_rng(16)
	perm_idx=[]
	for b in range(NPERM):
		k_=prm.random(rs_codes.max()+1)[rs_codes]
		perm_idx.append(st_+(rankdata(gs_*10.0+k_,method="ordinal")-1-st_))
	rows=[]
	for g in ["All"]+[r for r in bleach_regions if (SW.region==r).any()]:
		m=np.ones(len(SW),bool) if g=="All" else (SW.region==g).values
		D_=SW[m]
		ev=D_[D_.y].groupby("season").size()
		for l in L:
			fv=SW["s_" + str(l)].values
			v=site_sedi(D_,fv[m])
			nd=np.array([site_sedi(D_,fv[p_][m]) for p_ in perm_idx])
			d1=[site_sedi(mixed_sites(D_[D_.season!=x]),mixed_sites(D_[D_.season!=x])["s_" + str(l)].values) for x in ev.index]
			q=np.nanquantile(nd,QQ)
			rows.append(dict(region=g,lead=l,metric="sedi_within_site",value=v,clim=site_sedi(D_,SW["clim_all"].values[m]),null_median=np.nanmedian(nd),null_q=q,
				p_value=(np.sum(nd>=v)+1)/(np.isfinite(nd).sum()+1),significant=bool(v>q),drop1_min=np.nanmin(d1),
				drop1_max=np.nanmax(d1),n_sites=D_.site.nunique(),n_site_seasons=len(D_),n_events=int(D_.y.sum()),
				n_event_seasons=len(ev),max_season_share=ev.max()/ev.sum()))
	T=pd.DataFrame(rows)
	T.to_csv(OUT + "within_site_sedi.csv",index=False)
	print("SEDI within sites (value, significant vs zero, drop-one-season minimum)")
	print(T[T.lead.isin([0,1,3,5,7])].pivot_table(index="region",columns="lead",values=["value","significant","drop1_min"]).round(3).to_string())
