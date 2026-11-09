import os
import json
import urllib.request
import pandas as pd

#Hawaii Coral Bleaching Collaborative (HCBC, https://hcbc-uhm.hub.arcgis.com/pages/data) bleaching observations from the
#public ArcGIS feature services behind the hub's "HCBC 2015 / 2019 Bleached Coral Count" web maps:
# HCBC_2019_Observations (2,464 rows, Aug-Dec 2019), HCBC_2015_Observations (546, Oct-Nov 2015),
# PacIOOS_HCBC_2014_15_Observations (605: 2014 Northwestern Hawaiian Islands sites + the 2015 rows again)
#Pages of 1,000 records (the services' maximum). Output: data/raw/hcbc_<layer>.csv (all attributes, dates as epoch ms).
#Run locally from inside hawaii_external/.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
BASE="https://services1.arcgis.com/x4h61KaW16vFs7PM/arcgis/rest/services/"
LAYERS={"2019":"HCBC_2019_Observations","2015":"HCBC_2015_Observations","2014_15":"PacIOOS_HCBC_2014_15_Observations"}
for k,s in LAYERS.items():
	rows=[]
	while True:
		url=(BASE + s + "/FeatureServer/0/query?where=1%3D1&outFields=*&returnGeometry=false&orderByFields=ObjectId"
			+ "&resultRecordCount=1000&f=json&resultOffset=" + str(len(rows)))
		page=[f["attributes"] for f in json.load(urllib.request.urlopen(url,timeout=120)).get("features",[])]
		rows+=page
		if len(page)<1000:
			break
	pd.DataFrame(rows).to_csv("data/hawaii/raw/hcbc_" + k + ".csv",index=False)
	print(s,len(rows))
