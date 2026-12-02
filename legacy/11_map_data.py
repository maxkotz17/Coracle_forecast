import numpy as np
import pandas as pd
import xarray as xr
import sys
from coracle_utils import *

#Site-level fields for the forecast and attribution maps (12_plot_maps.py), merged from 05/06/08:
# - peak month and peak value of the ensemble-median monthly DHW curve (factual)
# - peak heat-driven bleaching (global impact model, central coefficients, zero-DHW baseline)
# - attribution metrics (06) and attributable bleaching (08, global model)
#Usage: python 11_map_data.py <tag, e.g. 2026-10_dGMT2025_coraltemp>

tag=sys.argv[1]
DHW=xr.open_dataset(OUT_DIR + "DHW_sites_" + tag + ".nc")

med=DHW.DHW_fact.median("member")
peak=med.max("lead_month")
peak_lead=med.argmax("lead_month")+1

coefs=pd.read_csv("model_outputs/global_linear_lat_coefs.csv",index_col=0).x
slope=coefs["DHW"]+coefs["DHW:abs_lat"]*DHW.abs_lat

out=pd.DataFrame({"Site_ID":DHW.Site_ID.values,"region":DHW.region.values,"lat":DHW.lat.values,"lon":DHW.lon.values,
	"peak_DHW":peak.values,"peak_lead_month":np.where(peak.values>0,peak_lead.values,0),
	"peak_month":np.where(peak.values>0,pd.DatetimeIndex(DHW.month.values)[peak_lead.values-1].month,0),
	"peak_bleach":np.clip(slope.values*peak.values,0,100)})

metrics=pd.read_csv(OUT_DIR + "site_metrics_" + tag + ".csv")
bleach=pd.read_csv(OUT_DIR + "site_bleaching_" + tag + ".csv")
bleach=bleach.loc[bleach.model=="global",["Site_ID","dBleach_median","dBleach_p05","dBleach_p95"]]
out=out.merge(metrics.drop(columns=["region","lat","lon"]),on="Site_ID").merge(bleach,on="Site_ID")
out.attrs=DHW.attrs
out.to_csv(OUT_DIR + "map_data_" + tag + ".csv",index=False)
print(out.describe().T.round(2))
