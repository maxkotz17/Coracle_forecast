import numpy as np
import pandas as pd

#Heat-driven bleaching from DHW for the impact-model specifications (PLAN_aerial_baseline.md, Stage 3):
# coracle_v1: global linear model with latitude interaction (07; LOYO refits of 37): f = (b + b_lat |lat|) DHW
# v2_mixed / v2_linear: regional models of 53 (model_outputs/<spec>/params.csv, vcov_<model>.csv):
#   linear f = b DHW; sigmoid f = A / (1 + exp(-(DHW - x0) / s)); heat-driven bleaching (zero-DHW baseline) f(DHW) - f(0)
#Model per forecast location (coord_id): its coral reef province (data/impact_regions.csv, 63: one region definition for fitting
#in 53 and application here; groups of MEOW provinces, user 2026-10-30); coral reef province No_model (Tropical Eastern
#Pacific) -> "None": no bleaching (NaN); coral reef provinces without a fitted model (params of older runs) -> Global. Forecast regions (pixel_map) are only used to group products and evaluation.
#Leave-one-year-out: held_out = survey year; a year absent from a model's data uses that model's full fit.
#Uncertainty: draws(n) gives parameter perturbations from the full-fit covariance (added to the central or LOYO values,
#as 41), one row per realisation. Since 2026-11-30 (as the Coracle attribution, ../Coracle/3_impact_model/08_parameter_draws.R): sigmoid
#perturbations are drawn on (logit(A / 100), x0, log s) with the delta-method covariance and added there, so 0 < A < 100 and s > 0 without
#clipping; a central A at its bound of 100 stays 100. Linear: on b, as before.
#v2_mixed since 2026-11-30 = the impact models of the Coracle attribution (109_impact_models_coracle.R; 53's version archived). Its
#Central Pacific and Red Sea models use the DHW of 2 months before the survey (params column lag); both provinces are in NO_BLEACHING, so
#bleach() never applies them (it would need lagged DHW).

#Coral reef provinces without a bleaching forecast or validation (user 2026-11-03, coracle_utils.FORECAST_PROVINCES): Tropical
#Eastern Pacific (no model), Red Sea & Arabia (model predicts ~0) and Central Pacific (no skill beyond the
#climatology at seasonal leads); these provinces are dropped from the DHW forecasts too
NO_BLEACHING={"No_model","Red_Sea","Central_Pacific"}
REGIONAL=["Caribbean","Coral_Triangle","Western_Indian_Ocean","GBR","Central_Pacific","Red_Sea","NW_Pacific"]
_loc=pd.read_csv("data/location_regions.csv").set_index("coord_id").ECOREGION
_ir=pd.read_csv("data/impact_regions.csv").set_index("ECOREGION").impact_region
IMPACT_REGION=_loc.map(_ir)
SPECS=("coracle_v1","v2_mixed","v2_linear")

def drop_excluded(S):
	"""v2 survey sample without the targeted exclusions of 65 and without surveys at locations without a bleaching model (data/excluded_surveys.csv; Coracle surveys matched by
	Site_ID, year and month; the new GBR surveys (survey ids from 1,000,000) are never excluded here)."""
	X=pd.read_csv("data/excluded_surveys.csv")
	key=lambda d:list(zip(d.Site_ID.astype(float).astype(int),d.Date_Year.astype(int),d.Date_Month.astype(int)))
	keep=~pd.Series(key(S),index=S.index).isin(set(key(X)))|(S.survey>=1000000)
	print("drop_excluded:",int((~keep).sum()),"surveys removed",flush=True)
	#No bleaching model (NO_BLEACHING regions, user 2026-10-30): no bleaching evaluation there
	nomodel=np.isin(IMPACT_REGION.reindex(S.coord_id.values).values,list(NO_BLEACHING))
	print("drop_excluded:",int(nomodel.sum()),"surveys in regions without a bleaching model removed",flush=True)
	return S[keep.values&~nomodel]

def threshold_surveys(S,thr):
	"""Validation surveys of the provinces evaluated at a bleaching threshold (coracle_utils.provinces_for; user 2026-12-06: no NW Pacific at >= 30%)."""
	from coracle_utils import provinces_for
	reg=pd.read_csv("data/location_regions.csv").set_index("coord_id").region.reindex(S.coord_id.values).values
	keep=np.isin(reg.astype(str),provinces_for("Bleaching",thr))
	print("threshold_surveys:",int(keep.sum()),"of",len(S),"surveys at >=",thr,"%",flush=True)
	return S[keep]

def threshold_arg(argv,default=10):
	"""Bleaching threshold from a "t<N>" argument (e.g. t30 -> 30) and its output subfolder ("t30/"; "" for the default)."""
	t=next((a for a in argv if len(a)>1 and a[0]=="t" and a[1:].isdigit()),None)
	return (int(t[1:]),t + "/") if t else (default,"")

def regions_reaching(spec,thr,dhw_max=20):
	"""Impact models whose central heat-driven bleaching f(dhw_max) - f(0) reaches thr (user 2026-10-30: a threshold is only
	evaluated where the fitted response can reach it within the observed heat range)."""
	I=Impact(spec)
	return {m for m in I.form if I.bleach(np.array([dhw_max]),np.array([m]))[0]>=thr}

def logistic(D,A,x0,s):
	return A/(1+np.exp(-(D-x0)/s))

class Impact:
	def __init__(self,spec,root="model_outputs/"):
		assert spec in SPECS or spec.startswith(("past_","pastmix_")),spec      #past_<cutoff>: past-only linear fits of 101; pastmix_<cutoff>: 105 (form by Delta BIC)
		self.spec=spec
		if spec=="coracle_v1":
			c=pd.read_csv(root + "global_linear_lat_coefs.csv",index_col=0).x
			self.form={"Global":"v1"}
			self.full={"Global":c[["DHW","DHW:abs_lat"]].values}
			L=pd.read_csv(root + "global_linear_lat_coefs_loyo.csv").set_index("Date_Year")
			self.loyo={"Global":{int(y):np.array([r.b_DHW,r.b_DHW_abs_lat]) for y,r in L.iterrows()}}
			self.vcov={"Global":pd.read_csv(root + "global_linear_lat_vcov.csv",index_col=0).loc[c.index,c.index].values}
			return
		P=pd.read_csv(root + spec + "/params.csv")
		self.form,self.full,self.loyo,self.vcov={},{},{},{}
		for m,g in P.groupby("model"):
			form=g.form.iloc[0]
			cols=["b"] if form=="linear" else ["A","x0","s"]
			self.form[m]=form
			self.full[m]=g.loc[g.held_out=="full",cols].values[0]
			self.loyo[m]={int(h):r[cols].values.astype(float) for h,r in g[g.held_out!="full"].set_index("held_out").iterrows()}
			V=pd.read_csv(root + spec + "/vcov_" + m + ".csv",index_col=0)
			names=["DHW"] if form=="linear" else ["A","x0","s"]
			V=V.loc[names,names].values
			if form=="sigmoid":
				#delta method to (logit(A / 100), x0, log s) at the full fit; A at its bound of 100: no variance in A
				A,_,sg=self.full[m]
				J=np.diag([0.0 if A>=100 else 1/(A*(1-A/100)),1.0,1/sg])
				V=J@V@J
			self.vcov[m]=V

	def model_of(self,coord_id):
		"""Model name per forecast location (array-like of coord_id; also used for surveys via their location)."""
		if self.spec=="coracle_v1":
			return np.full(len(coord_id),"Global",dtype=object)
		r=IMPACT_REGION.reindex(np.asarray(coord_id)).values
		return np.array(["None" if m in NO_BLEACHING else m if m in self.form else "Global" for m in r],dtype=object)

	def params(self,model,years=None):
		"""Central parameters, shape (n, k): full fit (years None) or leave-one-year-out per year."""
		if years is None:
			return self.full[model][None,:]
		return np.stack([self.loyo[model].get(int(y),self.full[model]) for y in years])

	def draws(self,n,rng):
		"""Parameter perturbations per model, shape (n, k), from the full-fit covariance."""
		return {m:rng.multivariate_normal(np.zeros(len(self.full[m])),V,size=n) for m,V in self.vcov.items()}

	def _perturb(self,model,theta,e):
		"""Central (or LOYO) parameters theta plus draws e: on b (linear), on (logit(A / 100), x0, log s) (sigmoid; A >= 100 stays 100)."""
		if self.form[model]!="sigmoid":
			return theta+e
		A=np.clip(theta[...,0],1e-6,100)
		with np.errstate(divide="ignore"):
			A1=np.where(A>=100,100.0,100/(1+np.exp(-(np.log(A/100)-np.log1p(-np.minimum(A,100-1e-9)/100)+e[...,0]))))
		return np.stack(np.broadcast_arrays(A1,theta[...,1]+e[...,1],np.exp(np.log(np.maximum(theta[...,2],1e-6))+e[...,2])),axis=-1)

	def _f(self,model,theta,D,abs_lat):
		form=self.form[model]
		if form=="v1":
			return (theta[...,0]+theta[...,1]*abs_lat)*D
		if form=="linear":
			return theta[...,0]*D
		A=np.clip(theta[...,0],0,100)
		x0=theta[...,1]
		s=np.maximum(theta[...,2],0.1)
		return logistic(D,A,x0,s)-logistic(0,A,x0,s)

	def bleach(self,dhw,models,abs_lat=None,years=None,eps=None):
		"""Heat-driven bleaching f(DHW) - f(0) (not clipped; NaN for model "None").
		dhw: (n,) or (n, r); models: (n,) model names (model_of); abs_lat: (n,) (coracle_v1 only); years: (n,) survey
		years for leave-one-year-out parameters, or None for the full fit; eps: draws() output, used when dhw is (n, r)
		with r realisations (parameters = central + eps[model][j] for realisation j)."""
		dhw=np.asarray(dhw,dtype=float)
		models=np.asarray(models)
		al=np.zeros(len(models)) if abs_lat is None else np.asarray(abs_lat,dtype=float)
		out=np.full(dhw.shape,np.nan)
		for m in np.unique(models):
			if m=="None":
				continue
			i=np.flatnonzero(models==m)
			th=self.params(m,None if years is None else np.asarray(years)[i])
			th=np.broadcast_to(th,(len(i),th.shape[1]))
			D=dhw[i]
			if D.ndim==1:
				out[i]=self._f(m,th,D,al[i])
			else:
				T=self._perturb(m,th[:,None,:],eps[m][None,:D.shape[1],:]) if eps is not None else th[:,None,:]
				out[i]=self._f(m,T,D,al[i][:,None])
		return out

def heat_driven_obs(S,spec,min_years=3,root="model_outputs/"):
	"""Observed heat-driven bleaching of validation surveys (user 2026-11-03): observed % bleached minus the zero-DHW baseline
	of the full fit of the survey's coral reef province model (53): site fixed effect (own effect only for sites fitted on
	>= min_years years, otherwise the mean site effect of its ecoregion, else of the province: a site effect estimated from one
	or two years largely absorbs those years' anomaly) + ecoregion x calendar-month effect + mean year effect (level only; the
	survey year's own year effect is kept: it carries the year-specific signal being verified) + f(0) (sigmoid models).
	The fixed effects are identified up to constants that cancel in this sum. S: Site_ID, Ecoregion_Name, Date_Month,
	coord_id, Percent_Bleached. Returns an array (NaN where the province has no bleaching model)."""
	I=Impact(spec,root)
	models=I.model_of(S.coord_id.values)
	F=pd.read_csv(root + spec + "/fixed_effects.csv.gz",dtype={"level":str,"held_out":str})
	F=F[F.held_out=="full"]
	site=S.Site_ID.astype("Int64").astype(str).values
	eco=S.Ecoregion_Name.astype(str).values
	ecomonth=(S.Ecoregion_Name.astype(str)+"_"+S.Date_Month.astype(int).astype(str)).values
	ny=pd.read_csv("data/benchmark_bleaching_panel_v2.csv",low_memory=False,usecols=["Site_ID","Date_Year"]).groupby("Site_ID").Date_Year.nunique()
	ny.index=pd.Index(ny.index).astype("Int64").astype(str)
	nys=pd.Series(site).map(ny).fillna(0).values
	site_eco=pd.Series(eco,index=site).groupby(level=0).first()
	B=np.full(len(S),np.nan)
	for m in np.unique(models):
		if m=="None" or m not in I.form:
			continue
		i=np.flatnonzero(models==m)
		f=F[F.model==m]
		fs=f[f.fe=="Site_ID"].set_index("level").value
		fe=f[f.fe=="Ecoregion_Name^Date_Month"].set_index("level").value
		fy=f[f.fe=="Date_Year"].value.mean()
		eco_mean=fs.groupby(site_eco.reindex(fs.index).values).mean()
		own=pd.Series(site[i]).map(fs).values
		em=pd.Series(eco[i]).map(eco_mean).values
		s_eff=np.where((nys[i]>=min_years)&np.isfinite(own),own,np.where(np.isfinite(em),em,fs.mean()))
		e=pd.Series(ecomonth[i]).map(fe).values
		e=np.where(np.isfinite(e),e,fe.mean())
		th=I.full[m]
		f0=0.0 if I.form[m]=="linear" else float(logistic(0,np.clip(th[0],0,100),th[1],max(th[2],0.1)))
		B[i]=s_eff+e+fy+f0
	return S.Percent_Bleached.values-B
