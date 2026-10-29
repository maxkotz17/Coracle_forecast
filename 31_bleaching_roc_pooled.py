import sys
import numpy as np
import pandas as pd
from skillplots import yesno_metrics

#ROC area of heat-driven bleaching for surveys with >= 10% bleaching, pooled over all population-level
#surveys (Coracle), using the global impact model with observed DHW (lead 0) or forecast DHW for the
#survey month issued 1-7 months earlier (ensemble mean of the predicted bleaching of members 0-24).
#Strata by survey month: all / El Nino windows (ONI events extended by 6 months, as 24) / non-El Nino.
#Climatological reference ("lead" -1): the same score with each site's mean observed DHW for the survey's
#calendar month (1985-2024; 26 + survey_clim_dhw.csv), i.e. no year-specific information.
#95% intervals by resampling sites (surveys at a site are not independent).
#Run locally on 26_survey_forecast_dhw.py allpop output.
#Optional argument "regional": DHW slope from the regional impact models (07; one DHW slope per region, by
#Ecoregion_Name via region_map.csv), global model elsewhere; outputs get the suffix "_regional".
#Optional argument "loyo": leave-one-year-out cross-validation; each survey's slope from the global model refitted
#without its own survey year (37_loyo_impact_model.R); outputs get the suffix "_loyo". Also writes
#bleaching_binary_loyo.csv: hit rate, false alarm ratio and frequency bias of "predicted heat-driven bleaching >= 10%"
#vs observed >= 10%, pooled per stratum, in-sample vs LOYO coefficients (slope-sensitive, unlike the ROC area).
#Always (last, so earlier outputs are unaffected): yes/no scores incl. SEDI of "predicted heat-driven bleaching >= 10%"
#per stratum and lead (bleaching_yesno[suffix].csv; 95% intervals by resampling sites), for 40_yesno_skill.py; and
#year-resampled intervals for these and the pooled ROC area (*_yearboot.csv). Pooled ROC outputs also give the paired
#forecast-minus-climatology ROC interval (diff_lo, diff_hi). Per region (Fig. 1e regions and all surveys): ROC area
#(with paired difference) and yes/no scores, site- and year-resampled (bleaching_scores_by_region[suffix][_yearboot].csv).

rng=np.random.default_rng(1)
nboot=500
thr=10
D="data/bleach_validation/"
#Optional second argument: impact-model specification of 53 (v2_mixed / v2_linear; impact.py): v2 survey sample (Coracle
#Population surveys + new GBR surveys, 26 v2), predictions f(DHW) - f(0) of the regional models (LOYO with "loyo"), outputs
#in model_outputs/<spec>/. Without it: Coracle sample and global model (coracle_v1), outputs as before.
spec=sys.argv[2] if len(sys.argv)>2 else None
OUT="model_outputs/" + (spec + "/" if spec else "")
vtag="v2" if spec else "allpop"
S=pd.read_csv(D + "surveys_" + vtag + ".csv",low_memory=False).merge(pd.read_csv(D + "survey_clim_dhw" + ("_v2" if spec else "") + ".csv"),on="survey")
if spec:
	from impact import drop_excluded
	S=drop_excluded(S)  #targeted exclusions of 65 (v2 sample only)
F=pd.read_parquet(D + "survey_forecast_dhw_" + vtag + ".parquet")
impact=sys.argv[1] if len(sys.argv)>1 else "global"
suffix="" if impact=="global" else "_" + impact
if spec is None:
	b=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
	S["slope"]=b["DHW"]+b["DHW:abs_lat"]*S.Latitude_Degrees.abs()
	if impact=="regional":
		rmap=pd.read_csv("model_outputs/region_map.csv").drop_duplicates("Ecoregion_Name").set_index("Ecoregion_Name").region
		rb={}
		for r in rmap.unique():
			try:
				rb[r]=pd.read_csv("model_outputs/regional_" + r + "_coefs.csv",index_col=0).x["DHW"]
			except FileNotFoundError:
				pass
		rs=S.Ecoregion_Name.map(rmap).map(rb)
		print("Surveys with a regional slope: " + str(rs.notna().sum()) + " of " + str(len(S)))
		S["slope"]=rs.fillna(S.slope)
	if impact=="loyo":
		L=pd.read_csv("model_outputs/global_linear_lat_coefs_loyo.csv").set_index("Date_Year")
		S["slope_in"]=S.slope
		S["slope"]=S.Date_Year.map(L.b_DHW)+S.Date_Year.map(L.b_DHW_abs_lat)*S.Latitude_Degrees.abs()
		print("LOYO slope minus in-sample slope over surveys: " + str((S.slope-S.slope_in).describe().round(3).to_dict()))
else:
	from impact import Impact
	IM=Impact(spec)
	S["model"]=IM.model_of(S.coord_id.values)
	print("Surveys per impact model: " + str(S.model.value_counts().to_dict()))
S["y"]=S.Percent_Bleached>=thr
t=pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M")
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
S["elnino"]=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(c,"M")) for a,c in windows],axis=0)

def score_matrix(pred_fn):
	"""Surveys x leads (-1 climatology, 0 observed DHW, 1-7 forecast: ensemble mean of the members' predictions)."""
	Fp=F.assign(pred=pred_fn(F))
	G=Fp.groupby(["survey","lead_month"]).pred.mean().reset_index()
	G=pd.concat([S[["survey"]].assign(lead_month=-1,pred=pred_fn(S.assign(dhw=S.clim_dhw))),
		S[["survey"]].assign(lead_month=0,pred=pred_fn(S.assign(dhw=S.obs_cell))),G],ignore_index=True)
	return G.pivot(index="survey",columns="lead_month",values="pred").loc[S.survey,list(range(-1,8))]
if spec is None:
	F=F.merge(S[["survey","slope"]],on="survey")
	M=score_matrix(lambda d:d.slope*d.dhw)
else:
	F=F.merge(S[["survey","model","Date_Year"]],on="survey")
	M=score_matrix(lambda d:IM.bleach(d.dhw.values,d.model.values,years=d.Date_Year.values if impact=="loyo" else None))
ok=M.notna().all(axis=1).values
if impact=="loyo":
	#Same score with the in-sample (full-fit) parameters
	if spec is None:
		M_in=score_matrix(lambda d:d.slope_in*d.dhw if "slope_in" in d else d.merge(S[["survey","slope_in"]],on="survey").slope_in.values*d.dhw.values).values[ok]
	else:
		M_in=score_matrix(lambda d:IM.bleach(d.dhw.values,d.model.values)).values[ok]
S=S[ok].reset_index(drop=True)
M=M[ok].values

def auc(score,y,w):
	"""Weighted ROC area (weights = bootstrap counts); ties count half."""
	o=np.argsort(score,kind="mergesort")
	s,yy,ww=score[o],y[o],w[o]
	#Group ties
	_,start=np.unique(s,return_index=True)
	end=np.append(start[1:],len(s))
	wpos=np.where(yy,ww,0.0)
	wneg=np.where(~yy,ww,0.0)
	neg_below=0.0
	num=0.0
	for a,e in zip(start,end):
		p=wpos[a:e].sum()
		n=wneg[a:e].sum()
		num+=p*(neg_below+0.5*n)
		neg_below+=n
	return num/(wpos.sum()*wneg.sum())

sites=S.Site_ID.values
usites,site_idx=np.unique(sites,return_inverse=True)
strata={"All":np.ones(len(S),bool),"El Nino":S.elnino.values,"non-El Nino":~S.elnino.values}
rows=[]
point={(k,l):auc(M[sel,l+1],S.y.values[sel],np.ones(sel.sum())) for k,sel in strata.items() for l in range(-1,8)}
boot={key:[] for key in point}
for i in range(nboot):
	cnt=np.bincount(rng.integers(0,len(usites),len(usites)),minlength=len(usites)).astype(float)
	w=cnt[site_idx]
	for k,sel in strata.items():
		for l in range(-1,8):
			boot[(k,l)].append(auc(M[sel,l+1],S.y.values[sel],w[sel]))
def paired_diff(boot,k,l):
	"""95% interval of ROC(lead l) - ROC(climatology) over the same bootstrap resamples (NaN for climatology itself)."""
	if l==-1:
		return np.nan,np.nan
	d=np.array(boot[(k,l)])-np.array(boot[(k,-1)])
	return np.nanquantile(d,0.025),np.nanquantile(d,0.975)
for (k,l),v in point.items():
	dlo,dhi=paired_diff(boot,k,l)
	rows.append(dict(stratum=k,lead=l,n=int(strata[k].sum()),n_bleached=int(S.y.values[strata[k]].sum()),
		auc=v,auc_lo=np.quantile(boot[(k,l)],0.025),auc_hi=np.quantile(boot[(k,l)],0.975),diff_lo=dlo,diff_hi=dhi))
R=pd.DataFrame(rows)
R.to_csv(OUT + "bleaching_roc_pooled" + suffix + ".csv",index=False)
print(R.round(3).to_string(index=False))

#Within-group ROC, separating the temporal and spatial parts of the pooled skill:
# - within regions (MEOW-based regions of the forecast products, 15; Coral Triangle split; "Other" excluded;
#   all years pooled within each region): WHEN reefs bleach
# - within survey years (all regions pooled within each year): WHERE reefs bleach
#Groups with >= 10 surveys with and >= 10 without bleaching >= 10%; mean ROC area over groups (equal weight).
#95% intervals by resampling sites (as for the pooled ROC).
S=S.merge(pd.read_csv("data/location_regions.csv")[["coord_id","region"]],on="coord_id",how="left")
rows=[]
diffs=[]
for kind,col in [("within regions","region"),("within years","Date_Year")]:
	groups=[g.index.values for k,g in S.groupby(col) if g.y.sum()>=10 and (~g.y).sum()>=10 and k!="Other"]
	print(kind + ": " + ", ".join(str(k) for k,g in S.groupby(col) if g.y.sum()>=10 and (~g.y).sum()>=10 and k!="Other"))
	print(kind + ": " + str(len(groups)) + " groups, " + str(sum(len(g) for g in groups)) + " surveys")
	def mean_auc(w):
		return np.array([np.nanmean([auc(M[g,l+1],S.y.values[g],w[g]) for g in groups]) for l in range(-1,8)])
	point=mean_auc(np.ones(len(S)))
	B=[]
	for i in range(nboot):
		cnt=np.bincount(rng.integers(0,len(usites),len(usites)),minlength=len(usites)).astype(float)
		B.append(mean_auc(cnt[site_idx]))
	B=np.array(B)
	#Paired difference lead 1 - observed DHW (columns: -1 clim, 0 obs, 1..7 leads)
	d=B[:,2]-B[:,1]
	diffs.append(dict(kind=kind,diff=point[2]-point[1],lo=np.nanquantile(d,0.025),hi=np.nanquantile(d,0.975)))
	rows.append(pd.DataFrame({"kind":kind,"lead":range(-1,8),"auc":point,"auc_lo":np.nanquantile(B,0.025,axis=0),
		"auc_hi":np.nanquantile(B,0.975,axis=0),"n_groups":len(groups),"n":sum(len(g) for g in groups)}))
W=pd.concat(rows,ignore_index=True)
W.to_csv(OUT + "bleaching_roc_within_groups" + suffix + ".csv",index=False)
print(W.round(3).to_string(index=False))
print("Lead 1 minus observed DHW (paired, resampling sites):")
print(pd.DataFrame(diffs).round(3).to_string(index=False))

#Per region (MEOW regions, as above): ROC area by lead, climatological reference (lead -1) and observed DHW
#(lead 0); 95% intervals by resampling sites within the region. All years pooled, and El Nino windows only
#(surveys in El Nino windows, as the pooled stratum above; "_elnino" outputs)
for stratum,sel,tag in [("All",np.ones(len(S),bool),""),("El Nino",S.elnino.values,"_elnino")]:
	rows=[]
	for k,g in S[sel].groupby("region"):
		if k=="Other" or g.y.sum()<10 or (~g.y).sum()<10:
			continue
		idx=g.index.values
		gs,gsi=np.unique(S.Site_ID.values[idx],return_inverse=True)
		point=[auc(M[idx,l+1],S.y.values[idx],np.ones(len(idx))) for l in range(-1,8)]
		B=[]
		for i in range(nboot):
			w=np.bincount(rng.integers(0,len(gs),len(gs)),minlength=len(gs)).astype(float)[gsi]
			B.append([auc(M[idx,l+1],S.y.values[idx],w) for l in range(-1,8)])
		B=np.array(B)
		rows.append(pd.DataFrame({"region":k,"lead":range(-1,8),"auc":point,"auc_lo":np.nanquantile(B,0.025,axis=0),
			"auc_hi":np.nanquantile(B,0.975,axis=0),"n":len(idx),"n_bleached":int(S.y.values[idx].sum())}))
	Rg=pd.concat(rows,ignore_index=True)
	Rg.to_csv(OUT + "bleaching_roc_by_region" + tag + suffix + ".csv",index=False)
	print(stratum)
	print(Rg[Rg.lead.isin([-1,0,1,4,7])].pivot(index="region",columns="lead",values="auc").round(3))

if impact=="loyo":
	#Binary forecast: predicted heat-driven bleaching >= thr vs observed >= thr
	rows=[]
	for coefs,MM in [("in-sample",M_in),("LOYO",M)]:
		for k,sel in strata.items():
			yy=S.y.values[sel]
			for l in range(-1,8):
				p=MM[sel,l+1]>=thr
				h,fa,mi=(p&yy).sum(),(p&~yy).sum(),(~p&yy).sum()
				rows.append(dict(coefs=coefs,stratum=k,lead=l,n=int(sel.sum()),n_bleached=int(yy.sum()),hits=int(h),
					false_alarms=int(fa),misses=int(mi),hit_rate=h/(h+mi),false_alarm_ratio=fa/(h+fa) if h+fa>0 else np.nan,
					freq_bias=(h+fa)/(h+mi)))
	Bn=pd.DataFrame(rows)
	Bn.to_csv(OUT + "bleaching_binary_loyo.csv",index=False)
	print(Bn[Bn.lead.isin([0,1,4,7])].set_index(["stratum","lead","coefs"])[["hits","false_alarms","misses","hit_rate","false_alarm_ratio","freq_bias"]].sort_index().round(3).to_string())

#Yes/no scores: predicted heat-driven bleaching >= thr vs observed >= thr, per stratum and lead (-1 climatology,
#0 observed DHW); per-unit contingency counts, units (sites, or survey years) resampled with the same weights for all
#strata and leads
def yesno_table(unit_idx,nunit):
	Wb=np.stack([np.bincount(rng.integers(0,nunit,nunit),minlength=nunit) for i in range(nboot)]).astype(float)
	rows=[]
	for k,sel in strata.items():
		yy=S.y.values[sel]
		for l in range(-1,8):
			p=M[sel,l+1]>=thr
			cats=np.stack([p&yy,~p&yy,p&~yy,~p&~yy],axis=1).astype(float)
			C=np.zeros((nunit,4))
			np.add.at(C,unit_idx[sel],cats)
			point=yesno_metrics(*C.sum(0))
			Cb=Wb@C
			boot=yesno_metrics(Cb[:,0],Cb[:,1],Cb[:,2],Cb[:,3])
			for name,v in point.items():
				rows.append(dict(stratum=k,lead=l,metric=name,value=float(v),lo=np.nanquantile(boot[name],0.025),
					hi=np.nanquantile(boot[name],0.975)))
	return pd.DataFrame(rows)
Y=yesno_table(site_idx,len(usites))
Y.to_csv(OUT + "bleaching_yesno" + suffix + ".csv",index=False)
print(Y[Y.lead.isin([-1,0,1,4,7])&Y.metric.isin(["hit_rate","false_alarm_ratio","freq_bias","sedi"])].pivot_table(
	index=["metric","stratum"],columns="lead",values="value").round(3).to_string())

#Alternative intervals resampling survey YEARS (surveys in the same year share the heat signal, so years rather than
#sites are the independent units for temporal skill): yes/no scores and pooled ROC area ("_yearboot" outputs)
uyears,year_idx=np.unique(S.Date_Year.values,return_inverse=True)
Y=yesno_table(year_idx,len(uyears))
Y.to_csv(OUT + "bleaching_yesno" + suffix + "_yearboot.csv",index=False)
boot={(k,l):[] for k in strata for l in range(-1,8)}
for i in range(nboot):
	w=np.bincount(rng.integers(0,len(uyears),len(uyears)),minlength=len(uyears)).astype(float)[year_idx]
	for k,sel in strata.items():
		for l in range(-1,8):
			boot[(k,l)].append(auc(M[sel,l+1],S.y.values[sel],w[sel]))
R=R.assign(auc_lo=[np.nanquantile(boot[(k,l)],0.025) for k,l in zip(R.stratum,R.lead)],
	auc_hi=[np.nanquantile(boot[(k,l)],0.975) for k,l in zip(R.stratum,R.lead)],
	diff_lo=[paired_diff(boot,k,l)[0] for k,l in zip(R.stratum,R.lead)],
	diff_hi=[paired_diff(boot,k,l)[1] for k,l in zip(R.stratum,R.lead)])
R.to_csv(OUT + "bleaching_roc_pooled" + suffix + "_yearboot.csv",index=False)
print("Year-resampled intervals: pooled ROC area")
print(R[R.lead.isin([0,1,4,7])].round(3).to_string(index=False))

#Per region (Fig. 1e regions, and all surveys): ROC area with paired forecast-minus-climatology interval, and yes/no
#scores; units (sites or survey years) resampled with the same weights for all regions, leads and climatology
def auc_fast(inv,nu,yy,w):
	"""Weighted ROC area from tie-group indices inv (scores ranked into nu groups); ties count half."""
	p=np.bincount(inv,weights=w*yy,minlength=nu)
	n=np.bincount(inv,weights=w*(~yy),minlength=nu)
	nb=np.cumsum(n)-n
	return (p*(nb+0.5*n)).sum()/(p.sum()*n.sum())

from skillplots import regions as fig_regions
groups={"All":np.ones(len(S),bool)}
for r in fig_regions:
	sel=(S.region==r).values
	if S.y.values[sel].sum()>=10 and (~S.y.values[sel]).sum()>=10:
		groups[r]=sel
for unit,(uidx,nunit) in [("",(site_idx,len(usites))),("_yearboot",(year_idx,len(uyears)))]:
	Wu=np.stack([np.bincount(rng.integers(0,nunit,nunit),minlength=nunit) for i in range(nboot)]).astype(float)
	rows=[]
	for g,sel in groups.items():
		yy=S.y.values[sel]
		rk={l:np.unique(M[sel,l+1],return_inverse=True) for l in range(-1,8)}
		pt={l:auc_fast(rk[l][1],len(rk[l][0]),yy,np.ones(sel.sum())) for l in range(-1,8)}
		bt={l:np.array([auc_fast(rk[l][1],len(rk[l][0]),yy,Wu[i][uidx[sel]]) for i in range(nboot)]) for l in range(-1,8)}
		for l in range(-1,8):
			d=bt[l]-bt[-1]
			rows.append(dict(group=g,lead=l,metric="roc",value=pt[l],lo=np.nanquantile(bt[l],0.025),hi=np.nanquantile(bt[l],0.975),
				diff_lo=np.nanquantile(d,0.025) if l>-1 else np.nan,diff_hi=np.nanquantile(d,0.975) if l>-1 else np.nan,
				n=int(sel.sum()),n_bleached=int(yy.sum())))
			p=M[sel,l+1]>=thr
			cats=np.stack([p&yy,~p&yy,p&~yy,~p&~yy],axis=1).astype(float)
			C=np.zeros((nunit,4))
			np.add.at(C,uidx[sel],cats)
			point=yesno_metrics(*C.sum(0))
			Cb=Wu@C
			boot_m=yesno_metrics(Cb[:,0],Cb[:,1],Cb[:,2],Cb[:,3])
			for name,v in point.items():
				rows.append(dict(group=g,lead=l,metric=name,value=float(v),lo=np.nanquantile(boot_m[name],0.025),
					hi=np.nanquantile(boot_m[name],0.975),n=int(sel.sum()),n_bleached=int(yy.sum())))
	Q=pd.DataFrame(rows)
	Q.to_csv(OUT + "bleaching_scores_by_region" + suffix + unit + ".csv",index=False)
	print("Per region" + unit + ": ROC and SEDI")
	print(Q[Q.lead.isin([-1,0,1,4,7])&Q.metric.isin(["roc","sedi"])].pivot_table(index=["metric","group"],columns="lead",values="value").round(3).to_string())
