import sys
import os
import numpy as np
import pandas as pd
import xarray as xr
from coracle_utils import *

#Monthly forecast maps (62): ensemble-median monthly maximum DHW (51 members) per forecast location and lead month
#1-7, from 05's per-part files (DHW_pixels<k>_<tag>.nc), for one or more tags.
#Output: OUT_DIR/monthly_maps/monthly_dhw_<tag>.csv.gz (coord_id, lat, lon, abs_lat, region, lead_month, month,
#dhw_median); copy to data/monthly_maps/.
#Usage: python 61_monthly_map_data.py <tag> [<tag> ...] (HPC, 1 CPU)

out=OUT_DIR + "monthly_maps/"
os.makedirs(out,exist_ok=True)
region_of=pd.read_csv("data/pixel_map.csv").set_index("coord_id").region
for tag in sys.argv[1:]:
	rows=[]
	for p in range(1,9):
		D=xr.open_dataset(OUT_DIR + "DHW_pixels" + str(p) + "_" + tag + ".nc")
		med=D.DHW_fact.median("member").values  #(lead, site)
		ids=D.Site_ID.values
		for l in range(D.sizes["lead_month"]):
			rows.append(pd.DataFrame({"coord_id":ids,"lat":D.lat.values,"lon":D.lon.values,"abs_lat":D.abs_lat.values,
				"region":region_of.loc[ids].values,"lead_month":l+1,"month":pd.Timestamp(D.month.values[l]).strftime("%Y-%m"),
				"dhw_median":med[l]}))
		D.close()
	pd.concat(rows).to_csv(out + "monthly_dhw_" + tag + ".csv.gz",index=False)
	print("Saved",tag,flush=True)
