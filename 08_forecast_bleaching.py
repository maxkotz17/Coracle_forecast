import numpy as np
import pandas as pd
import xarray as xr
import sys
from coracle_utils import *

#Translate forecast factual/counterfactual DHW (05_forecast_cf_DHW.py) into bleaching with the
#linear FE impact models (07_regional_impact_models.R):
# - global:   dB/dDHW = b_DHW + b_DHW:abs_lat * |lat|   (Coracle baseline)
# - regional: dB/dDHW = b_DHW,region for sites in regions with a regional fit, global otherwise
#Spread: realisations combining ensemble member, slope bootstrap sample and impact-coefficient draw.
#Fixed effects cancel in the attributable change dB = dB/dDHW * (DHW_fact - DHW_cf). For levels
#(% of sites with bleaching >= 10%) the heat-driven component dB/dDHW * DHW is used, i.e. bleaching
#relative to DHW=0 at the same site/year/season.
#Usage: python 08_forecast_bleaching.py <DHW_sites file in OUT_DIR>

fname=sys.argv[1]
tag=fname.replace("DHW_sites_","").replace(".nc","")
DHW=xr.open_dataset(OUT_DIR + fname)
#One impact-coefficient draw per realisation (05: each realisation = ensemble member x slope sample)
ndraw=DHW.sizes["real"]
#Factual DHW of each realisation's member
DHW_fact=DHW.DHW_fact.isel(member=DHW.member_idx)
bl_thresh=10
rng=np.random.default_rng(42)

def coef_draws(name):
	coefs=pd.read_csv("model_outputs/" + name + "_coefs.csv",index_col=0).x
	vcov=pd.read_csv("model_outputs/" + name + "_vcov.csv",index_col=0).loc[coefs.index,coefs.index]
	return pd.DataFrame(rng.multivariate_normal(coefs.values,vcov.values,size=ndraw),columns=coefs.index)

#Slopes dB/dDHW (draw, site) for each impact model
abs_lat=DHW.abs_lat.values
g=coef_draws("global_linear_lat")
slope_global=g["DHW"].values[:,np.newaxis]+g["DHW:abs_lat"].values[:,np.newaxis]*abs_lat[np.newaxis,:]
slope_regional=slope_global.copy()
comparison=pd.read_csv("model_outputs/regional_comparison.csv")
for reg in comparison.region:
	idx=DHW.region.values==reg
	slope_regional[:,idx]=coef_draws("regional_" + reg)["DHW"].values[:,np.newaxis]
slopes={"global":xr.DataArray(slope_global.astype(np.float32),dims=("real","Site_ID")),
	"regional":xr.DataArray(slope_regional.astype(np.float32),dims=("real","Site_ID"))}

regions=["Global"] + sorted(np.unique(DHW.region.values))
site_rows=[]
ts_rows=[]
for model,slope in slopes.items():
	#Bleaching (real, lead_month, Site_ID)
	B_f=slope*DHW_fact
	B_c=slope*DHW.DHW_cf
	dB=(B_f-B_c).max("lead_month")
	site_rows.append(pd.DataFrame({"Site_ID":DHW.Site_ID.values,"region":DHW.region.values,"model":model,
		"dBleach_median":dB.median("real").values,
		"dBleach_p05":dB.quantile(0.05,"real").values,
		"dBleach_p95":dB.quantile(0.95,"real").values,
		"P_bleach10_fact":(B_f.max("lead_month")>=bl_thresh).mean("real").values,
		"P_bleach10_cf":(B_c.max("lead_month")>=bl_thresh).mean("real").values}))
	for reg in regions:
		sel=np.ones(DHW.sizes["Site_ID"],bool) if reg=="Global" else DHW.region.values==reg
		for scen,B in [("fact",B_f),("cf",B_c)]:
			pct=100*(B.isel(Site_ID=sel)>=bl_thresh).mean("Site_ID")
			for l in DHW.lead_month.values:
				x=pct.sel(lead_month=l).values.ravel()
				ts_rows.append(dict(region=reg,model=model,nsites=int(sel.sum()),threshold=bl_thresh,scenario=scen,
					lead_month=l,month=pd.Timestamp(DHW.month.sel(lead_month=l).values),
					median=np.median(x),p05=np.quantile(x,0.05),p95=np.quantile(x,0.95)))

site=pd.concat(site_rows)
site.to_csv(OUT_DIR + "site_bleaching_" + tag + ".csv",index=False)
ts=pd.DataFrame(ts_rows)
ts.to_csv(OUT_DIR + "region_bleaching_timeseries_" + tag + ".csv",index=False)

print(site.groupby(["model","region"]).agg(nsites=("Site_ID","size"),dBleach=("dBleach_median","median"),
	dBleach_mean=("dBleach_median","mean")).round(2))
peak=ts.groupby(["model","region","scenario"])["median"].max().unstack("scenario")
print("Peak monthly % of sites with bleaching >= " + str(bl_thresh) + "% (median over members x draws):")
print(peak.round(1))
