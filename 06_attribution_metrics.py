import numpy as np
import pandas as pd
import xarray as xr
import sys
from coracle_utils import *

#Attribution metrics for forecast DHW (output of 05_forecast_cf_DHW.py):
# - per site: forecast-season max DHW (factual, counterfactual), attributable dDHW, ensemble
#   probabilities of DHW>=4/8, probability ratio and fraction of attributable risk
# - per region and month: % of sites with DHW>=4/8 (factual, counterfactual) across members/realisations
#Usage: python 06_attribution_metrics.py <DHW_sites file in OUT_DIR>

fname=sys.argv[1]
tag=fname.replace("DHW_sites_","").replace(".nc","")
DHW=xr.open_dataset(OUT_DIR + fname)
thresholds=[4,8]
#Spread over ensemble members (factual) and realisations, each pairing a member with a slope
#bootstrap sample (counterfactual, attributable)

#Per site, forecast-season maximum
smax_f=DHW.DHW_fact.max("lead_month")
smax_c=DHW.DHW_cf.max("lead_month")
#Factual of each realisation's member, so attributable changes are within-member
dDHW=smax_f.isel(member=DHW.member_idx)-smax_c

site=pd.DataFrame({"Site_ID":DHW.Site_ID.values,"region":DHW.region.values,"lat":DHW.lat.values,"lon":DHW.lon.values,
	"DHWmax_fact_median":smax_f.median("member").values,"DHWmax_cf_median":smax_c.median("real").values,
	"dDHW_median":dDHW.median("real").values,"dDHW_p05":dDHW.quantile(0.05,"real").values,
	"dDHW_p95":dDHW.quantile(0.95,"real").values})
for t in thresholds:
	p_f=(smax_f>=t).mean("member").values
	p_c=(smax_c>=t).mean("real").values
	site["P"+str(t)+"_fact"]=p_f
	site["P"+str(t)+"_cf"]=p_c
	with np.errstate(divide="ignore",invalid="ignore"):
		site["PR"+str(t)]=p_f/p_c
		site["FAR"+str(t)]=1-p_c/p_f
	#"Yes" forecast as in the forecast product: at least half the members reach the threshold
	site["exposed"+str(t)+"_fact"]=p_f>=0.5
	site["exposed"+str(t)+"_cf"]=p_c>=0.5
site.to_csv(OUT_DIR + "site_metrics_" + tag + ".csv",index=False)

#Per region and month, % of sites exceeding thresholds, distribution across members
regions=["Global"] + sorted(np.unique(DHW.region.values))
rows=[]
for reg in regions:
	sub=DHW if reg=="Global" else DHW.sel(Site_ID=DHW.region==reg)
	for t in thresholds:
		for scen,var in [("fact","DHW_fact"),("cf","DHW_cf")]:
			pct=100*(sub[var]>=t).mean("Site_ID")
			for l in DHW.lead_month.values:
				x=pct.sel(lead_month=l).values.ravel()
				rows.append(dict(region=reg,nsites=sub.sizes["Site_ID"],threshold=t,scenario=scen,lead_month=l,
					month=pd.Timestamp(DHW.month.sel(lead_month=l).values),median=np.median(x),
					p05=np.quantile(x,0.05),p95=np.quantile(x,0.95)))
ts=pd.DataFrame(rows)
ts.to_csv(OUT_DIR + "region_DHW_timeseries_" + tag + ".csv",index=False)

#Summary
print(DHW.attrs)
summ=site.groupby("region").agg(nsites=("Site_ID","size"),DHWmax_fact=("DHWmax_fact_median","median"),
	DHWmax_cf=("DHWmax_cf_median","median"),dDHW=("dDHW_median","median"),
	exposed4_fact=("exposed4_fact","sum"),exposed4_cf=("exposed4_cf","sum"),
	exposed8_fact=("exposed8_fact","sum"),exposed8_cf=("exposed8_cf","sum"))
print(summ.round(2))
print("Sites exposed to DHW>=4 (>=50% of members) only because of current warming:",
	int((site.exposed4_fact & ~site.exposed4_cf).sum()),"of",int(site.exposed4_fact.sum()))
print("Sites exposed to DHW>=8 only because of current warming:",
	int((site.exposed8_fact & ~site.exposed8_cf).sum()),"of",int(site.exposed8_fact.sum()))
