import os
import sys
import hashlib
import zipfile
import datetime
import requests
import pandas as pd

#Download every openly accessible GBR bleaching file used by 02_harmonise.py from its persistent URL / DOI landing
#link into data/raw/<source>/, skipping files already present. Records URL, first access date, size and SHA-256 in
#data/raw/download_log.csv. Zip archives are extracted next to the zip (nested zips too).
#Restricted / request-only datasets are NOT downloaded (see data/sources.csv, written by 02).
#Run from inside gbr_external/: python 01_download.py [--force]

os.chdir(os.path.dirname(os.path.abspath(__file__)))
RAW="data/gbr/raw/"
FORCE="--force" in sys.argv

#(source folder, file name, URL, landing page / DOI)
#eAtlas nextcloud "sharealias" links are the persistent links given in the eAtlas metadata; they redirect to a
#public share, whose content is fetched with <share>/download.
FILES=[
	("berkelmans_aerial_1998_2002","bleaching_1998_2002.zip","https://nextcloud.eatlas.org.au/apps/sharealias/a/565358",
		"https://eatlas.org.au/data/uuid/2a17791d-8175-481b-8d31-c25f02e66ef6"),
	("nesp_twq_5_7_cantin","nesp_twq_5_7_bleaching_surveys.zip","https://nextcloud.eatlas.org.au/apps/sharealias/a/gbr-nesp-twq-5-7-aims-bleaching-assessment-bleaching-surveys",
		"https://eatlas.org.au/data/uuid/2805dd6c-1391-4df4-8137-e2a97f35a254"),
	("jcu_hughes2018_nature","Data_Global_warming_transforms_coral_reef_assemblages.zip",
		"https://researchdata.jcu.edu.au/default/rdmp/pubrecord/cd02747c58e654ad4812e8c9463783b2/pubattach/8a6d0082bfae7e052e1b87c3db004e48?pubId=16b8774ca262131b430148506083d3ef",
		"https://doi.org/10.4225/28/5a725ee7548a7"),
	("jcu_hughes2018_ncc","2016-2017data.csv",
		"https://researchdata.jcu.edu.au/default/rdmp/pubrecord/41a903fbdbd09c44b1e9725753957ace/pubattach/eb7f78cbf6e91b25c622a2a7359914cd?pubId=b5b9f5649f05fddf27ad0f5b681bcef4",
		"https://doi.org/10.25903/5beb6e4173f88"),
	("hughes2021_mendeley","tncdys47mh-3.zip","https://data.mendeley.com/public-api/zip/tncdys47mh/download/3",
		"https://doi.org/10.17632/tncdys47mh.3"),
	("ecorrap_2022_alvareznoriega","2022-Bleaching-central-GBR-Latest.zip",
		"https://zenodo.org/api/records/14752226/files/open-AIMS/2022-Bleaching-central-GBR-Latest.zip/content",
		"https://doi.org/10.5281/zenodo.14752226"),
	("aims_keppel_2020_page","Page_et_al_2022_Keppel_2020_Bleaching_Data.xlsx",
		"https://api.aims.gov.au/data-v2.0/b4014ccb-06e0-45ca-a507-3dea7e0f442b/files/Page_et_al_2022_Keppel_2020_Bleaching_Data.xlsx",
		"https://apps.aims.gov.au/metadata/view/b4014ccb-06e0-45ca-a507-3dea7e0f442b"),
	("eakin2026_gcbe3","41467_2025_67506_MOESM4_ESM.xlsx",
		"https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-67506-w/MediaObjects/41467_2025_67506_MOESM4_ESM.xlsx",
		"https://doi.org/10.1038/s41467-025-67506-w"),
	("aims_aerial_2024_report","Aerial_Bleaching_GBR2024Report_AIMS.pdf",
		"https://api.aims.gov.au/data-v2.0/3fd37e52-12cf-4b59-8873-96b82bc955c9/files/FINAL-Aerial%20Bleaching%20GBR2024Report_AIMS_Final_15Apr2024_0.pdf",
		"https://doi.org/10.25845/GSQ2-X012"),
	#Stage 1a (aerial sources review, not harmonised yet): Western Australia 2025, DBCA aerial (images/videos) + in-water
	#observations compiled by AIMS; CC BY-NC-SA 3.0 AU. See aerial_sources_review.md
	("aims_wa_bleaching_2025","WA_Bleaching_2025.xlsx",
		"https://api.aims.gov.au/data-v2.0/0b4ab989-aceb-4782-921a-f9ebe55c4600/files/WA_Bleaching_2025.xlsx",
		"https://apps.aims.gov.au/metadata/view/0b4ab989-aceb-4782-921a-f9ebe55c4600"),
	#Reference only (overlap check in 03): full GCBD with its original Data_Source column
	("gcbd_bcodmo","global_bleaching_environmental.csv",
		"https://datadocs.bco-dmo.org/dataset/773466/file/B11vA82u7y2Owp/global_bleaching_environmental.csv",
		"https://www.bco-dmo.org/dataset/773466"),
]

def resolve(url):
	if "nextcloud.eatlas.org.au/apps/sharealias" in url:
		r=requests.get(url,allow_redirects=False,timeout=60)
		return r.headers["Location"].rstrip("/") + "/download"
	return url

def sha256(path):
	h=hashlib.sha256()
	with open(path,"rb") as f:
		for b in iter(lambda: f.read(1<<20),b""):
			h.update(b)
	return h.hexdigest()

def extract(path):
	#Extract a zip (and any zips inside it) into <path without .zip>/
	out=path[:-4]
	if not os.path.isdir(out):
		with zipfile.ZipFile(path) as z:
			z.extractall(out)
	for root,_,files in os.walk(out):
		for f in files:
			if f.lower().endswith(".zip"):
				extract(os.path.join(root,f))

logf=RAW + "download_log.csv"
log=pd.read_csv(logf) if os.path.exists(logf) else pd.DataFrame(columns=["source","file","url","landing_page","access_date","bytes","sha256"])
for src,fname,url,landing in FILES:
	d=RAW + src + "/"
	os.makedirs(d,exist_ok=True)
	path=d + fname
	if os.path.exists(path) and not FORCE:
		print("present: " + path)
	else:
		print("downloading: " + url)
		r=requests.get(resolve(url),timeout=600,headers={"User-Agent":"Coracle_forecast research download (python requests)"})
		r.raise_for_status()
		with open(path,"wb") as f:
			f.write(r.content)
		log=log[~((log.source==src)&(log.file==fname))]
	if not ((log.source==src)&(log.file==fname)).any():
		log=pd.concat([log,pd.DataFrame([{"source":src,"file":fname,"url":url,"landing_page":landing,
			"access_date":datetime.date.today().isoformat(),"bytes":os.path.getsize(path),"sha256":sha256(path)}])])
	else:
		#check the stored checksum against the file on disk
		s=sha256(path)
		if log.loc[(log.source==src)&(log.file==fname),"sha256"].iloc[0]!=s:
			print("WARNING: checksum differs from download_log.csv for " + path)
	if fname.lower().endswith(".zip"):
		extract(path)
log.to_csv(logf,index=False)
print(log[["source","file","access_date","bytes"]].to_string(index=False))
