import numpy as np
import pandas as pd
import xarray as xr
import sys
from coracle_utils import *

#Summary statistics of the forecast over a window of lead months, by region and globally:
# - % of sites exposed to DHW>=4/8 and bleaching>=10/20% (threshold reached at any point in the
#   window in >=50% of members (forecast) or realisations (counterfactual)), and % of those
#   exposed only because of current warming
# - fraction of attributable forecast risk FAFR = 1 - P_cf/P_f (sites with P_f >= 0.1), and the % (>= x)
#   of sites with FAFR above thresholds 0-1 (sites with P_f < 0.1 count as not exceeding)
#Bleaching: global impact model, one coefficient draw per realisation (as 08), zero-DHW baseline.
#Usage: python 13_forecast_stats.py <tag> [first lead month, default 2] [last lead month, default 7]

tag=sys.argv[1]
l0=int(sys.argv[2]) if len(sys.argv)>2 else 2
l1=int(sys.argv[3]) if len(sys.argv)>3 else 7
DHW=xr.open_dataset(OUT_DIR + "DHW_sites_" + tag + ".nc").sel(lead_month=slice(l0,l1))
months=pd.DatetimeIndex(DHW.month.values)
window=months[0].strftime("%b %Y") + "-" + months[-1].strftime("%b %Y")
print("Window: " + window)

#Window maximum: forecast (member), forecast per realisation (real), counterfactual (real)
f_mem=DHW.DHW_fact.max("lead_month")
f_real=DHW.DHW_fact.isel(member=DHW.member_idx).max("lead_month")
c_real=DHW.DHW_cf.max("lead_month")

#Global impact model, coefficient draws as in 08_forecast_bleaching.py
rng=np.random.default_rng(42)
coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
vcov=pd.read_csv("model_outputs/global_linear_lat_vcov.csv",index_col=0).loc[coefs.index,coefs.index]
g=rng.multivariate_normal(coefs.values,vcov.values,size=DHW.sizes["real"])
slope=xr.DataArray(g[:,[0]]+g[:,[1]]*DHW.abs_lat.values[np.newaxis,:],dims=("real","Site_ID"))
#Bleaching is linear in DHW, so its window maximum is the slope times the window-maximum DHW
#(for positive slopes; negative-slope draws give no bleaching)
B_f=(slope*f_real).clip(min=0)
B_c=(slope*c_real).clip(min=0)

#Exceedance probabilities per site
P={("DHW",4):((f_mem>=4).mean("member"),(c_real>=4).mean("real")),
	("DHW",8):((f_mem>=8).mean("member"),(c_real>=8).mean("real")),
	("Bleaching",10):((B_f>=10).mean("real"),(B_c>=10).mean("real")),
	("Bleaching",20):((B_f>=20).mean("real"),(B_c>=20).mean("real"))}

region=DHW.region.values
regions=["Global","Caribbean","Coral_Triangle","East_Africa","GBR","SW_Pacific","Red_Sea","Eastern_Indo_Pacific","Other"]
far_thresholds=np.round(np.arange(0,1.0001,0.01),2)

rows=[]
curves=[]
for (var,t),(p_f,p_c) in P.items():
	p_f=p_f.values
	p_c=p_c.values
	exposed=p_f>=0.5
	attributable=exposed & (p_c<0.5)
	valid=p_f>=0.1
	with np.errstate(divide="ignore",invalid="ignore"):
		fafr=np.where(valid,1-p_c/p_f,np.nan)
	for reg in regions:
		sel=np.ones(len(region),bool) if reg=="Global" else region==reg
		n=sel.sum()
		rows.append(dict(region=reg,nsites=n,metric=var + " >= " + str(t) + ("%" if var=="Bleaching" else ""),
			pct_sites_exposed=100*exposed[sel].mean(),
			pct_of_exposed_attributable=100*attributable[sel].sum()/max(exposed[sel].sum(),1),
			pct_sites_attributable=100*attributable[sel].mean(),
			pct_sites_FAFR_gt_0p5=100*np.nansum(fafr[sel]>0.5)/n,
			median_FAFR=np.nanmedian(fafr[sel]) if valid[sel].any() else np.nan))
		for x in far_thresholds:
			curves.append(dict(region=reg,variable=var,threshold=t,FAFR_threshold=x,
				pct_sites=100*np.nansum(fafr[sel]>=x)/n))

table=pd.DataFrame(rows)
table.insert(0,"window",window)
table.to_csv(OUT_DIR + "forecast_stats_" + tag + "_leads" + str(l0) + "-" + str(l1) + ".csv",index=False)
pd.DataFrame(curves).to_csv(OUT_DIR + "FAFR_curves_" + tag + "_leads" + str(l0) + "-" + str(l1) + ".csv",index=False)
pd.set_option("display.width",250)
print(table.loc[table.region=="Global"].drop(columns=["window"]).round(1).to_string(index=False))
