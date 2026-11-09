import os
import re
import urllib.request
import urllib.parse
import http.cookiejar

#Florida Reef Resilience Program Disturbance Response Monitoring (FRRP DRM), coral condition along transects 1 and 2
#(colonies > 4 cm in randomly placed 1 x 10 m belts; annual summer surveys, new random sites each year), 2005-2024, from
#https://coraldrm.org (FWC; "FRRP 2005-2024 Data Download", Transect 1 & 2), all batches, subregions and zones.
#Bleaching code per colony: P pale, PB partially bleached, BL bleached, empty = unbleached.
#Output: data/raw/FRRP_TRANSECT_1_2_EXPORT.csv. Run locally from inside Atlantic_external/.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
cj=http.cookiejar.CookieJar()
op=urllib.request.build_opener(urllib.request.HTTPCookieProcessor(cj))
op.addheaders=[("User-Agent","Mozilla/5.0")]
page=op.open("https://coraldrm.org/DataDownload/FRRPTransectDataDownload?type=FRRP_TRANSECT_ONE_AND_TWO",timeout=120).read().decode("utf8","ignore")
act,body=[f for f in re.findall(r'<form method="POST" action="([^"]+)">(.*?)</form>',page,re.S) if "ExportRawCoralData" in f[0]][0]
fields=dict(re.findall(r'<input[^>]*name="([^"]+)"[^>]*value="([^"]*)"',body))
for k in fields:
	if k.startswith(("BatchChecks","SubregionChecks","ZoneChecks")):
		fields[k]="True"
data=op.open(urllib.request.Request("https://coraldrm.org" + act,data=urllib.parse.urlencode(fields).encode()),timeout=900).read()
open("data/atlantic/raw/FRRP_TRANSECT_1_2_EXPORT.csv","wb").write(data)
print("Saved data/raw/FRRP_TRANSECT_1_2_EXPORT.csv,",len(data),"bytes")
