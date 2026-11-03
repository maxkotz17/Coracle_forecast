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
#as 41), one row per realisation; A clipped to [0, 100] and s to >= 0.1 after perturbation.

#Coral reef provinces without a bleaching forecast or validation (user 2026-10-30): Tropical Eastern Pacific (no model), Red Sea &
#Arabia and SW Pacific & E Indo-Pacific (fitted in 53/67 for reference; flat responses, no evidence of a bleaching effect
#in the data): DHW forecast and attribution only
NO_BLEACHING={"No_model","Red_Sea","SW_Pacific"}
REGIONAL=["Caribbean","Coral_Triangle_S","Coral_Triangle_NE","Western_Indian_Ocean","GBR","SW_Pacific","Red_Sea","NW_Pacific"]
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

def threshold_arg(argv,default=10):
	"""Bleaching threshold from a "t<N>" argument (e.g. t40 -> 40) and its output subfolder ("t40/"; "" for the default)."""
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
		assert spec in SPECS,spec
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
			self.vcov[m]=V.loc[names,names].values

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
				T=th[:,None,:]+(eps[m][None,:D.shape[1],:] if eps is not None else 0)
				out[i]=self._f(m,T,D,al[i][:,None])
		return out
