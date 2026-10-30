import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

#Shared rules for the survey additions to the v2 impact-model panel (all surveys outside the Coracle panel: gbr_external,
#hawaii_external, nwpacific_external, Atlantic_external, noaa_crw_external, mermaid_topup), user decisions 2026-10-30
#after the external review (review_external_additions.txt):
# - literal copies (same year-month, within COPY_KM, % within 0.5) of a record from another source are not used; the
#   policy of gbr_external (A1): different records of bleaching at the same reef are separate observations
# - within a database, a record that literally copies a record of another programme at the same position (within
#   XPROG_KM) is a double submission of one survey: the copy in the smaller programme is not used
# - programme-name variants of one programme are merged before site clustering (PROGRAMME_VARIANTS)
# - post-peak (Coracle models peak bleaching): a survey is post-peak if the maximum monthly DHW of the previous 6 months
#   reached >= PEAK_MIN and the DHW of the survey month is below half of it (the heat the corals experienced has passed,
#   so the survey's DHW no longer measures it). Applied to every survey (first visits too); heat-based, never on the
#   bleaching value. The rule of the Coracle-panel sensitivity test 66 (N = 6 months)

COPY_KM=5
XPROG_KM=0.5
PEAK_LAGS=[-6,-5,-4,-3,-2,-1]
PEAK_MIN=4
DHW_LAGS=list(range(-6,6))

#Variants of the same programme in the NOAA CRW database SOURCE field (co-located records, or the same person)
PROGRAMME_VARIANTS={"VI TCRMP":"US Virgin Islands Territorial Coral Reef Monitoring Program",
	"Cindy Lewis":"Cynthia Lewis","Cindy Lewis & Tom Bartlett":"Cynthia Lewis","Lang":"Judith C. Lang",
	"Ponce-Taylor":"Daniel Ponce-Taylor","Kramer":"Philip A. Kramer","McClanhan":"Tim McClanahan"}

xy=lambda la,lo:np.c_[np.asarray(la,float)*111.2,(np.asarray(lo,float)%360)*111.2*np.cos(np.deg2rad(np.asarray(la,float)))]

def normalise_programme(p):
	p=pd.Series(p).astype(str).str.replace(r";\s*submitted to Coral Reef Watch.*$","",regex=True).str.strip()
	return p.replace(PROGRAMME_VARIANTS).values

def literal_copies(lat,lon,year,month,pct,ref_lat,ref_lon,ref_year,ref_month,ref_pct,km=COPY_KM):
	"""True where a record has a reference record in the same year-month within km with % within 0.5"""
	ry,rm,rp=np.asarray(ref_year),np.asarray(ref_month),np.asarray(ref_pct,float)
	if not len(ry):
		return np.zeros(len(lat),bool)
	t=cKDTree(xy(ref_lat,ref_lon))
	return np.array([bool(((ry[p]==y)&(rm[p]==m)&(np.abs(rp[p]-v)<0.6)).any()) if p else False
		for p,y,m,v in zip(t.query_ball_point(xy(lat,lon),km),np.asarray(year),np.asarray(month),np.asarray(pct,float))])

def cross_programme_copies(lat,lon,year,month,pct,programme,km=XPROG_KM):
	"""True for the copy in a cross-programme literal-copy pair within one database: the record of the programme with
	fewer records (ties: the alphabetically later name)"""
	prog=np.asarray(programme).astype(str)
	size=pd.Series(prog).map(pd.Series(prog).value_counts()).values
	y,m,v=np.asarray(year),np.asarray(month),np.asarray(pct,float)
	out=np.zeros(len(prog),bool)
	for i,nb in enumerate(cKDTree(xy(lat,lon)).query_ball_point(xy(lat,lon),km)):
		nb=np.asarray(nb)
		c=nb[(prog[nb]!=prog[i])&(y[nb]==y[i])&(m[nb]==m[i])&(np.abs(v[nb]-v[i])<0.6)]
		out[i]=bool(((size[c]>size[i])|((size[c]==size[i])&(prog[c]<prog[i]))).any())
	return out

def peak6(D):
	"""Maximum monthly DHW of the previous 6 months (columns dhw_lag-6 .. dhw_lag-1)"""
	return D[["dhw_lag" + str(k) for k in PEAK_LAGS]].max(1)

def post_peak(dhw,peak):
	return (np.asarray(peak)>=PEAK_MIN)&(np.asarray(dhw)<0.5*np.asarray(peak))
