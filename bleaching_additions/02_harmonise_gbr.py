import os
import re
import warnings
import numpy as np
import pandas as pd
import geopandas as gpd

#Harmonise the GBR bleaching observations downloaded by 01_download.py into one table (one row per survey
#observation: reef x date for aerial surveys, site/station x date[x depth] for in-water surveys) and write the
#provenance table of all sources found (incl. restricted / request-only ones that are not downloaded).
#Outputs: data/gbr_bleaching_harmonised.csv (overlap flags are added by 03), data/sources.csv
#Bleaching measures are kept as reported (bleaching_measure_original, bleaching_units). Two numeric columns:
#  percent_bleached            % bleached reported by the source, or computed arithmetically from the source's own
#                              colony / point counts (definition in percent_bleached_definition)
#  percent_bleached_converted  only for categorical measures, using a DOCUMENTED category -> % mapping
#                              (conversion_reference); empty where no documented mapping exists
#Colony / point counts give % of LIVE colonies (points) bleached: recently dead colonies are excluded from the
#denominator (as Reef Check's % of the coral population bleached and the RHIS % of living coral bleached).
#post_peak: True for documented post-peak follow-up surveys of an event (Keppel June / October 2020), which are not
#used for the impact model (Coracle models peak bleaching)
#Run from inside gbr_external/: python 02_harmonise.py

os.chdir(os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore",category=UserWarning)
RAW="data/gbr/raw/"
NESP=RAW + "nesp_twq_5_7_cantin/nesp_twq_5_7_bleaching_surveys/BleachingSurveys/BleachingSurveys/"
MEND=RAW + "hughes2021_mendeley/tncdys47mh-3/Code and Data for Emergent properties in the responses of tropical corals to recurrent climate extremes/data/"

#Documented conversion of the GBR aerial 0-4 categories (0 <1%, 1 1-10%, 2 10-30%, 3 30-60%, 4 >60% of corals
#bleached; Berkelmans et al. 2004, Hughes et al. 2017) to % bleached: category mid-points used for the GBR aerial
#scores in the GCBE3 database (Eakin et al. 2026, Nat Commun 17:1318, Supplementary Data 1, column
#"MID-POINT_OF_RANGE_(% BLEACHING)"; <1% is entered there as 0)
AERIAL_MID={0:0.0,1:5.5,2:20.5,3:45.5,4:80.5}
AERIAL_REF="Category mid-points as used for GBR aerial scores in Eakin et al. 2026 Nat Commun 17:1318 Suppl. Data 1 (0:<1%->0, 1:1-10%->5.5, 2:10-30%->20.5, 3:30-60%->45.5, 4:>60%->80.5)"
AERIAL_UNITS="aerial category 0-4 (0 <1%, 1 1-10%, 2 10-30%, 3 30-60%, 4 >60% of coral bleached)"
NESP_CAT_UNITS="category 0-4 on the aerial scale (0 <1%, 1 1-10%, 2 10-30%, 3 30-60%, 4 >60%), converted from in-water data by Cantin et al. 2021"

CIT={
	"berkelmans_aerial_1998_2002":"Berkelmans R, De'ath G, Kininmonth S, Skirving WJ (2004) Coral Reefs 23:74-83; data: Berkelmans & De'ath (2016) eAtlas, https://eatlas.org.au/data/uuid/2a17791d-8175-481b-8d31-c25f02e66ef6",
	"jcu_hughes2018_nature":"Hughes TP et al. (2018) Global warming transforms coral reef assemblages. Nature 556:492-496; data: JCU, doi:10.4225/28/5a725ee7548a7",
	"jcu_hughes2018_ncc":"Hughes TP, Kerry JT, Connolly SR et al. (2019) Ecological memory modifies the cumulative impact of recurrent climate extremes. Nat Clim Change 9:40-43; data: JCU, doi:10.25903/5beb6e4173f88",
	"hughes2021_mendeley":"Hughes TP et al. (2021) Emergent properties in the responses of tropical corals to recurrent climate extremes. Curr Biol 31:5393-5399; data: Mendeley Data doi:10.17632/tncdys47mh.3",
	"nesp_twq_5_7_cantin":"Cantin NE, Klein-Salas E, Frade P (2021) Spatial variability in coral bleaching severity and mortality during the 2016 and 2017 GBR coral bleaching events. NESP TWQ report, RRRC; data: eAtlas https://eatlas.org.au/data/uuid/2805dd6c-1391-4df4-8137-e2a97f35a254",
	"eakin2026_gcbe3":"Eakin CM et al. (2026) Severe and widespread coral reef damage during the 2014-2017 Global Coral Bleaching Event. Nat Commun 17:1318, doi:10.1038/s41467-025-67506-w, Supplementary Data 1",
	"ecorrap_2022_alvareznoriega":"Alvarez-Noriega M et al. (2025) Challenging paradigms around the role of colony size, taxa, and environment on bleaching susceptibility. Glob Change Biol, doi:10.1111/gcb.70090; data: Zenodo doi:10.5281/zenodo.14752226",
	"aims_keppel_2020_page":"Page CA, Giuliano C, Bay LK, Randall CJ (2023) High survival following bleaching underscores the resilience of a frequently disturbed region of the GBR. Ecosphere 14:e4280; data: AIMS https://apps.aims.gov.au/metadata/view/b4014ccb-06e0-45ca-a507-3dea7e0f442b",
}
URL={
	"berkelmans_aerial_1998_2002":"https://eatlas.org.au/data/uuid/2a17791d-8175-481b-8d31-c25f02e66ef6",
	"jcu_hughes2018_nature":"https://doi.org/10.4225/28/5a725ee7548a7",
	"jcu_hughes2018_ncc":"https://doi.org/10.25903/5beb6e4173f88",
	"hughes2021_mendeley":"https://doi.org/10.17632/tncdys47mh.3",
	"nesp_twq_5_7_cantin":"https://eatlas.org.au/data/uuid/2805dd6c-1391-4df4-8137-e2a97f35a254",
	"eakin2026_gcbe3":"https://doi.org/10.1038/s41467-025-67506-w",
	"ecorrap_2022_alvareznoriega":"https://doi.org/10.5281/zenodo.14752226",
	"aims_keppel_2020_page":"https://apps.aims.gov.au/metadata/view/b4014ccb-06e0-45ca-a507-3dea7e0f442b",
}
LIC={
	"berkelmans_aerial_1998_2002":"CC BY 3.0 AU",
	"jcu_hughes2018_nature":"CC BY-NC 4.0",
	"jcu_hughes2018_ncc":"CC BY-NC 4.0",
	"hughes2021_mendeley":"CC BY 4.0",
	"nesp_twq_5_7_cantin":"CC BY 3.0 AU",
	"eakin2026_gcbe3":"CC BY 4.0 (article and supplementary information)",
	"ecorrap_2022_alvareznoriega":"CC BY 4.0",
	"aims_keppel_2020_page":"CC BY-NC 3.0 AU",
}

COLS=["source","sub_source","source_id","dataset_doi_or_url","citation","licence","data_type","method_detail",
	"reef_or_site_name","site_id_source","lat","lon","coord_note","year","month","day","date_note","depth_m",
	"bleaching_measure_original","bleaching_units","percent_bleached","percent_bleached_definition","bleach_cat_0_4",
	"percent_bleached_converted","conversion_reference","post_peak"]
rows=[]

def add(df,source,**const):
	df=df.copy()
	df["source"]=source
	df["dataset_doi_or_url"]=URL[source.split(":")[0]]
	df["citation"]=CIT[source.split(":")[0]]
	df["licence"]=LIC[source.split(":")[0]]
	for k,v in const.items():
		df[k]=v
	for c in COLS:
		if c not in df:
			df[c]=np.nan
	rows.append(df[COLS])
	print(source + (" / " + str(const.get("sub_source")) if "sub_source" in const else "") + ": " + str(len(df)) + " rows")

def aerial_conv(df,cat="bleach_cat_0_4"):
	df["percent_bleached_converted"]=df[cat].map(AERIAL_MID)
	df["conversion_reference"]=pd.Series(AERIAL_REF,index=df.index).where(df.percent_bleached_converted.notna())
	return df

#--- 1. AIMS aerial surveys 1998 and 2002 (Berkelmans et al. 2004) ------------------------------------------------
#Raw rating 1-5 (1 >60% ... 5 <1%; About file and Cantin et al. 2021 recoding table) -> 0-4 = 5 - rating.
#Positions are reef label points given to 0.01 deg. Some reefs have 2 ratings in a year (kept: separate rows of
#the source file) and 30 rows have no reef ID (position only); source_id = year + row number of bleach9802.csv.
b=pd.read_csv(RAW + "berkelmans_aerial_1998_2002/bleaching_1998_2002/bleach9802.csv")
b["bleach_cat_0_4"]=5-b.bleach
b["source_id"]="Berk_" + b.year.astype(str) + "_row" + (b.index+1).astype(str)
rf=b.rfid.astype("Int64").astype(str).str.zfill(5)
b["site_id_source"]=(rf.str[:2] + "-" + rf.str[2:] + b.subid).where(b.rfid.notna())
b["reef_or_site_name"]=b.name
b["lat"]=b.lat
b["lon"]=b.long
b["month"]=np.where(b.year==2002,3,np.nan)
b["date_note"]=np.where(b.year==1998,"aerial survey window 1998-03-09 to 1998-04-10","aerial survey window 2002-03-03 to 2002-03-20")
b["bleaching_measure_original"]="rating " + b.bleach.astype(str)
b["bleaching_units"]="Berkelmans 5-point aerial rating (1 >60%, 2 30-60%, 3 10-30%, 4 1-10%, 5 <1% of coral bleached); bleach_cat_0_4 = 5 - rating"
b=aerial_conv(b)
add(b,"berkelmans_aerial_1998_2002",sub_source="aerial 1998/2002",data_type="aerial",
	method_detail="aerial survey, whole-reef visual estimate from ~160 m (fixed wing/helicopter), AIMS/GBRMPA",
	coord_note="reef label point, 0.01 deg precision")

#Dates of the 2016 / 2017 JCU aerial surveys per reef from the Cantin et al. compilation (same reef IDs)
h16=gpd.read_file(NESP + "Hughes2016_aerial.shp")
h16["date"]=pd.to_datetime(h16.DateSurvey,format="%d/%m/%Y")
h16=h16.drop_duplicates("ReefID").set_index("ReefID").date
h17=gpd.read_file(NESP + "Hughes2017_aerial.shp")
h17["date"]=pd.to_datetime(h17.surveyDate)
h17=h17.drop_duplicates("reefID").set_index("reefID").date

def set_date(df,d):
	df["year"]=d.dt.year
	df["month"]=d.dt.month
	df["day"]=d.dt.day
	return df

#--- 2. JCU aerial survey 2016 (Hughes et al. 2017, 2018) -----------------------------------------------------------
J="jcu_hughes2018_nature/Data_Global_warming_transforms_coral_reef_assemblages/"
a=pd.read_excel(RAW + J + "AerialSurveyData.xlsx")
a=set_date(a,a.ReefID.map(h16))
a["year"]=2016
#21 reef IDs occur twice with different positions/scores (kept); source_id includes the row number
a["source_id"]=a.ReefID + "_2016_row" + (a.index+2).astype(str)
a["site_id_source"]=a.ReefID
a["reef_or_site_name"]=a.ReefName
a["lat"]=a.Latitude
a["lon"]=a.Longitude
a["bleach_cat_0_4"]=a.BleachingCategory
a["bleaching_measure_original"]="score " + a.BleachingCategory.astype(str)
a["bleaching_units"]=AERIAL_UNITS
a=aerial_conv(a)
add(a,"jcu_hughes2018_nature",sub_source="aerial 2016",data_type="aerial",
	method_detail="aerial survey from ~150 m (light aircraft/helicopter), 2-4 observers, reef-level score; ground-truthed at 104 reefs",
	coord_note="reef position from GBR features dataset (reef centroid/label)",
	date_note="survey date per reef from Cantin et al. compilation (Hughes2016_aerial)")

#--- 3. JCU in-water surveys 2016, 63 reefs (Hughes et al. 2018 Nature) ----------------------------------------------
w=pd.read_excel(RAW + J + "InWaterSurveyData.xlsx")
w.columns=["ReefID","DHW","InstantMortality","PercentBleached","ChangeInCover","DeltaMDS"]
pos=a.drop_duplicates("ReefID").set_index("ReefID")
w["lat"]=w.ReefID.map(pos.Latitude)
w["lon"]=w.ReefID.map(pos.Longitude)
w["reef_or_site_name"]=w.ReefID.map(pos.ReefName)
w["coord_note"]="reef position from the aerial table (same ReefID), not the transect position"
#reefs not in the aerial table: centroid of the GBR features polygons with that label (reef features preferred)
F=gpd.read_file(RAW + "nesp_twq_5_7_cantin/nesp_twq_5_7_bleaching_surveys/BaseLayers/BaseLayers/TS_AIMS_NESP_Torres_Strait_Features_V1b_with_GBR_Features.shp")
F=F[F.LABEL_ID.isin(w.ReefID[w.lat.isna()])].copy()
F["isreef"]=F.FEAT_NAME=="Reef"
F=F[F.isreef | ~F.LABEL_ID.isin(F.LABEL_ID[F.isreef])].dissolve("LABEL_ID",aggfunc="first")
cen=F.to_crs(3577).centroid.to_crs(4283)
miss=w.lat.isna() & w.ReefID.isin(F.index)
w.loc[miss,"lat"]=w.ReefID[miss].map(cen.y)
w.loc[miss,"lon"]=w.ReefID[miss].map(cen.x)
w.loc[miss,"reef_or_site_name"]=w.ReefID[miss].map(F.GBR_NAME)
w.loc[miss,"coord_note"]="centroid of GBR features polygon(s) with this reef ID (reef not in the aerial table)"
w.loc[w.lat.isna(),"coord_note"]="no position: reef ID not found in the aerial table or GBR features"
w["year"]=2016
w["source_id"]=w.ReefID + "_inwater_2016"
w["site_id_source"]=w.ReefID
w["bleaching_measure_original"]=w.PercentBleached
w["bleaching_units"]="PercentBleached (%) per reef, mean over in-water transects (Hughes et al. 2018 Nature)"
w["percent_bleached"]=w.PercentBleached
add(w,"jcu_hughes2018_nature",sub_source="in-water 2016",data_type="transect",
	method_detail="in-water transects at the peak of bleaching (Mar/Apr 2016), reef mean of % of coral colonies bleached",
	date_note="March/April 2016 (peak of bleaching); exact dates not given",
	percent_bleached_definition="% of corals bleached (reef mean of transects), as reported")

#--- 4. JCU aerial survey 2017 (Hughes et al. 2019 NCC data; 2016 rows of this file duplicate source 2) ----------
n=pd.read_csv(RAW + "jcu_hughes2018_ncc/2016-2017data.csv")
n=n[n.Year==2017].copy()
n=set_date(n,n.ReefID.map(h17))
n["year"]=2017
n["source_id"]=n.ReefID + "_2017"
n["site_id_source"]=n.ReefID
n["reef_or_site_name"]=n.ReefName
n["lat"]=n.Latitude
n["lon"]=n.Longitude
n["bleach_cat_0_4"]=n.AerialScore
n["bleaching_measure_original"]="score " + n.AerialScore.astype(str)
n["bleaching_units"]=AERIAL_UNITS
n=aerial_conv(n)
add(n,"jcu_hughes2018_ncc",sub_source="aerial 2017",data_type="aerial",
	method_detail="aerial survey from ~150 m, reef-level score (JCU)",
	coord_note="reef position from GBR features dataset (reef centroid/label)",
	date_note="survey date per reef from Cantin et al. compilation (Hughes2017_aerial)")

#--- 5. Aerial survey 2020 (Hughes et al. 2021 Curr Biol data). Six score classes (0-5): the data package does not
#define them, so no conversion to % is made (see Hughes et al. 2021 methods) ---------------------------------------
m=pd.read_csv(MEND + "bleach_2020.csv")
m["year"]=2020
m["month"]=3
m["source_id"]=m.ReefID + "_2020"
m["site_id_source"]=m.ReefID
m["lat"]=m.Lat_unique
m["lon"]=m.Long_unique
m["bleaching_measure_original"]="score " + m.score.astype(str)
m["bleaching_units"]="aerial score 0-5 (six classes; class definitions not given in the data package - check Hughes et al. 2021); bin.score in source = score >= 3"
add(m,"hughes2021_mendeley",sub_source="aerial 2020",data_type="aerial",
	method_detail="aerial survey of 1,036 reefs, March 2020 (JCU/GBRMPA), reef-level score",
	coord_note="reef position (Long_unique/Lat_unique)",date_note="March 2020; exact dates not given")

#--- 6. Cantin et al. 2021 compilation (NESP TWQ 5.7): sources not available elsewhere ---------------------------
#(Berkelmans 1998/2002 and Hughes 2016/2017 layers duplicate sources 1, 2 and 4 and are not added again)
#6a AIMS aerial 2017 (Townsville-Cairns, with GBRMPA)
x=gpd.read_file(NESP + "AIMS2017_aerial.shp")
x=set_date(x,pd.to_datetime(x.SurveyDate))
x["source_id"]="AIMSa2017_" + x.GAZ_LOC_CO + x.SUB_ID
x["site_id_source"]=x.GAZ_LOC_CO + x.SUB_ID
x["reef_or_site_name"]=x.GBR_NAME
x["lat"]=x.Latitude
x["lon"]=x.Longitude
x["bleach_cat_0_4"]=x.bleachCat
x["bleaching_measure_original"]="score " + x.bleachCat.astype(str)
x["bleaching_units"]=AERIAL_UNITS
x=aerial_conv(x)
add(x,"nesp_twq_5_7_cantin",sub_source="AIMS aerial 2017",data_type="aerial",
	method_detail="aerial survey Townsville-Cairns, 9 Mar 2017 (AIMS/GBRMPA)",coord_note="reef position")

#6b AIMS in-water 2016 and 2017: 1 m belt transects, colonies > 5 cm scored (1 healthy, 3 paling/1-50% bleached,
#4 51-90%, 5 100% white, 6 recently dead); CAT.* are % of colonies per class; BLEACH_PER = 100 - CAT.1
months={"January":1,"February":2,"March":3,"April":4,"May":5,"June":6}
for f in ["AIMS2016_inwater","AIMS2017_inwater"]:
	x=gpd.read_file(NESP + f + ".shp")
	x["year"]=x.YEAR.astype(int)
	x["month"]=x.MONTH.map(lambda v: months.get(v,v)).astype(int)
	x["day"]=x.DAY.astype(int)
	x["source_id"]=f + "_" + x.STATION_NA.str.replace(" ","_") + "_" + x.year.astype(str) + x.month.astype(str).str.zfill(2) + x.day.astype(str).str.zfill(2)
	x["site_id_source"]=x.STATION_NA
	x["reef_or_site_name"]=x.REEF_NAME.str.title() + " - " + x.STATION_NA
	x["lat"]=x.LAT
	x["lon"]=x.LONG
	x["depth_m"]=x.DEPTH
	x["bleaching_measure_original"]="BLEACH_PER=" + x.BLEACH_PER.round(2).astype(str) + "; CAT1/3/4/5/6=" + x[["CAT.1","CAT.3","CAT.4","CAT.5","CAT.6"]].round(1).astype(str).agg("/".join,axis=1)
	x["bleaching_units"]="% of hard coral colonies per bleaching class (1 healthy, 3 pale/1-50%, 4 51-90%, 5 100% white, 6 recently dead); BLEACH_PER = 100 - CAT.1"
	#% of live colonies bleached: classes 3+4+5 of the live classes 1+3+4+5 (recently dead excluded). The class %s do
	#not sum to 100 in some rows (2 of 57 in 2016, e.g. 141% at Davies NE Front slope; 32 of 40 in 2017, mostly inshore
	#MMP stations, where BLEACH_PER also differs from 100 - CAT.1): flagged "renormalised" and not used by 04 (the
	#2017 layer is internally inconsistent; worth querying with AIMS)
	csum=x[["CAT.1","CAT.3","CAT.4","CAT.5","CAT.6"]].sum(axis=1)
	off=(csum-100).abs()>1
	live=x["CAT.1"] + x["CAT.3"] + x["CAT.4"] + x["CAT.5"]
	x["percent_bleached"]=100*(x["CAT.3"] + x["CAT.4"] + x["CAT.5"])/live
	x["percent_bleached_definition"]=np.where(off,"% of live colonies bleached (classes 3+4+5 of 1+3+4+5); classes in the source sum to "
		+ csum.round(1).astype(str) + "%, renormalised (source inconsistent; BLEACH_PER=" + x.BLEACH_PER.round(1).astype(str) + ")",
		"% of live colonies bleached (classes 3+4+5 of 1+3+4+5; recently dead excluded); source BLEACH_PER also counts recently dead")
	x["bleach_cat_0_4"]=x.bleachCat
	add(x,"nesp_twq_5_7_cantin",sub_source=f,data_type="transect",
		method_detail="AIMS in-water 1 m belt transects (flat 2 m, crest 3 m, slope 7-9 m), colonies > 5 cm",
		coord_note="station position")

#6c Baird 2016 (Far North, 1 m belt transects to 27 m): only the aerial-scale category is provided
x=gpd.read_file(NESP + "Baird2016_inwater.shp")
x["date"]=pd.to_datetime(x.date.str[:10])
x=set_date(x,x.date)
x["source_id"]="Baird2016_" + x.site.str.replace(" ","_") + "_" + x.index.astype(str)
x["site_id_source"]=x.site
x["reef_or_site_name"]=x.site
x["lat"]=x.latitude
x["lon"]=x.longitude
x["bleach_cat_0_4"]=x.bleachCat
x["bleaching_measure_original"]="category " + x.bleachCat.astype(str)
x["bleaching_units"]=NESP_CAT_UNITS
x=aerial_conv(x)
add(x,"nesp_twq_5_7_cantin",sub_source="Baird2016_inwater",data_type="transect",
	method_detail="in-water 1 m belt transects to 27 m (Baird), categories converted to the aerial scale by the compilers; % not provided",
	coord_note="survey position (several positions per site)")

#6d Frade et al. 2018 (UQ): 1 m x 75 m belt transects at 5/10/25/40 m, counts of colonies > 10 cm per class
x=gpd.read_file(NESP + "Frade2016_inwater.shp")
tot=x.Cat_1 + x.Cat_3 + x["Cat4+5"]
x["year"]=2016
x["month"]=5
x["source_id"]="Frade2016_" + x.location + "_" + x.depth.astype(str) + "m"
x["site_id_source"]=x.location
x["reef_or_site_name"]=x["Reef Name"] + " (" + x.location + ")"
x["lat"]=x.latitude
x["lon"]=x.longitude
x["depth_m"]=x.depth
x["bleaching_measure_original"]="counts healthy/pale/bleached/dead=" + x[["Cat_1","Cat_3","Cat4+5","Cat_6"]].astype(int).astype(str).agg("/".join,axis=1)
x["bleaching_units"]="counts of colonies per class (Cat_1 healthy, Cat_3 minor/paling 1-50%, Cat4+5 51-100% bleached, Cat_6 recently dead)"
x["percent_bleached"]=100*(x.Cat_3 + x["Cat4+5"])/tot
x["bleach_cat_0_4"]=x.bleachCat
add(x,"nesp_twq_5_7_cantin",sub_source="Frade2016_inwater",data_type="transect",
	method_detail="UQ in-water 1 m x 75 m belt transects at 5-40 m depth, colonies > 10 cm (Frade et al. 2018)",
	coord_note="site position",date_note="14-23 May 2016",
	percent_bleached_definition="% of live colonies bleached (Cat_3 + Cat4+5 of Cat_1 + Cat_3 + Cat4+5; recently dead excluded)")

#6e GBRMPA field management RHIS 2016 (Reef Health and Impact Surveys, 5 m radius plots; site = 3+ RHIS)
x=gpd.read_file(NESP + "GBRMPA2016_inwater.shp")
x=set_date(x,pd.to_datetime(x["obs.date"],format="%d/%m/%Y"))
x["source_id"]="GBRMPA2016_" + x["reef.id"] + "_" + x.site.astype(str)
x["site_id_source"]=x["reef.id"] + "_site" + x.site.astype(str)
x["reef_or_site_name"]=x["reef.id"]
x["lat"]=x.Latitude
x["lon"]=x.Longitude
x["depth_m"]=x["Survey.Dep"]
x["bleaching_measure_original"]="Bleached C=" + x["Bleached C"].round(2).astype(str) + "; impact=" + x["Bleach Imp"].astype(str)
x["bleaching_units"]="RHIS mean visual estimate of % of living coral bleached (field 'Bleached C') over nsurvs plots; GBRMPA impact class"
x["percent_bleached"]=x["Bleached C"]
x["bleach_cat_0_4"]=x.bleachCat
add(x,"nesp_twq_5_7_cantin",sub_source="GBRMPA2016_inwater",data_type="other",
	method_detail="RHIS rapid visual in-water survey (5 m radius plots, 1-9 m), GBRMPA field management staff; not a transect",
	coord_note="site position",
	percent_bleached_definition="visual estimate of % of living coral bleached (RHIS), site mean")

#6f Eye on the Reef RHIS 2015-2017 (COTS control teams, rangers, tourism operators). One RHIS = one 5 m radius plot;
#plots are averaged to sites (one row per site visit, as a transect): plots of the same programme on the same reef
#and day within SITE_KM of each other (single linkage) form a site. % bleached = Total.blea, the observer's estimate
#of % of living coral bleached (RHIS; Beeden et al. 2014), averaged over the site's plots. Not used: bleachPERC
#(compilers' unweighted mean of the life-form % over 7 life forms, absent forms counted as 0, so it understates
#extent). Tourism surveys have no Total.blea and Rapid surveys only a category ("None" / "Low"): kept with % empty.
#Survey programme 'Reef Health' (RHIS by trained management/COTS-control staff) = other; 'Tourism' / 'Rapid'
#(tourism-operator monitoring) = citizen_science
from scipy.cluster.hierarchy import fcluster,linkage
SITE_KM=0.3
x=pd.concat([gpd.read_file(NESP + f + ".shp").drop(columns="geometry").assign(sub_source=f)
	for f in ["EoR2015_inwater","EoR2016_inwater","EoR2017_inwater"]],ignore_index=True)
x["date"]=pd.to_datetime(x.date)
x["tb"]=pd.to_numeric(x["Total.blea"],errors="coerce")
x["Reef.ID"]=x["Reef.ID"].fillna("NoReef")
def site_clusters(g):
	if len(g)==1:
		return pd.Series(1,index=g.index)
	km=np.c_[g.Latitude*111.2,g.Longitude*111.2*np.cos(np.deg2rad(g.Latitude))]
	return pd.Series(fcluster(linkage(km,"single"),SITE_KM,"distance"),index=g.index)
x["site_k"]=x.groupby(["Survey.Pro","Reef.ID","date"],group_keys=False)[["Latitude","Longitude"]].apply(site_clusters)
G=x.groupby(["sub_source","Survey.Pro","Reef.ID","Reef.Name","date","site_k"],dropna=False)
x=G.agg(lat=("Latitude","mean"),lon=("Longitude","mean"),depth_m=("Depth.m","mean"),n_plots=("unique","size"),
	n_plots_pct=("tb","count"),percent_bleached=("tb","mean"),reef_level=("coordinate",lambda v:(v=="reef-level").all()),
	swim=("Swim.Type",lambda v:"/".join(sorted(set(v.dropna().astype(str))))),
	tb_text=("Total.blea",lambda v:"/".join(sorted(set(v.dropna().astype(str))))),
	habitat=("Habitat",lambda v:"/".join(sorted(set(v.dropna().astype(str)))))).reset_index()
x=set_date(x,x.date)
x["source_id"]="EoR_" + x["Reef.ID"] + "_" + x.date.dt.strftime("%Y%m%d") + "_" + x["Survey.Pro"].str.replace(" ","") + "_s" + x.site_k.astype(str)
x["site_id_source"]=x["Reef.ID"] + "_" + x.lat.round(3).astype(str) + "_" + x.lon.round(3).astype(str)
x["reef_or_site_name"]=x["Reef.Name"]
x["coord_note"]=np.where(x.reef_level,"reef-level position (no survey coordinates)","mean position of the site's plots")
x["data_type"]=np.where(x["Survey.Pro"]=="Reef Health","other","citizen_science")
x["method_detail"]=("Eye on the Reef " + x["Survey.Pro"] + " survey (" + x.swim + "); " + np.where(x["Survey.Pro"]=="Reef Health",
	"RHIS 5 m radius visual estimates","tourism-operator monitoring") + ", mean of " + x.n_plots.astype(str) + " plot(s) within "
	+ str(int(SITE_KM*1000)) + " m on the same reef and day; habitat " + x.habitat)
x["bleaching_measure_original"]=np.where(x.n_plots_pct>0,"mean Total bleached=" + x.percent_bleached.round(2).astype(str) + " over "
	+ x.n_plots_pct.astype(str) + " plot(s)","Total bleached=" + x.tb_text.replace("","not recorded"))
x["bleaching_units"]=np.where(x["Survey.Pro"]=="Rapid","Rapid survey category (None / Low); no %",
	"RHIS observer estimate of % of living coral bleached (Total.blea), mean over the site's plots")
add(x,"nesp_twq_5_7_cantin",percent_bleached_definition="visual estimate of % of living coral bleached (RHIS Total.blea), site mean of 5 m radius plots")

#--- 7. GCBE3 database (Eakin et al. 2026) - in-situ surveys 2014-2017 in the GBR box -----------------------------
#(aerial rows there duplicate sources 2, 4 and 6a). PERCENT_BLEACHED is either a number or a range; for ranges the
#database's own mid-point column is used as the documented conversion.
e=pd.read_excel(RAW + "eakin2026_gcbe3/41467_2025_67506_MOESM4_ESM.xlsx",sheet_name="Bleaching & Mortality Database")
for c in ["LATITUDE","LONGITUDE"]:
	e[c]=pd.to_numeric(e[c],errors="coerce")
e=e[e.LATITUDE.between(-25,-9)&e.LONGITUDE.between(142,155)&(e.SURVEY_TYPE=="In-situ")].copy()
e["year"]=e.YEAR
e["month"]=e.MONTH
e["day"]=pd.to_numeric(e.DATE,errors="coerce")
e["source_id"]="GCBE3_" + e.DATA_ID.astype(str)
e["site_id_source"]=e.SITE_NAME.fillna(e.LOCATION)
e["reef_or_site_name"]=(e.LOCATION.astype(str) + " - " + e.SITE_NAME.fillna("").astype(str)).str.rstrip(" -")
e["lat"]=e.LATITUDE
e["lon"]=e.LONGITUDE
e["depth_m"]=pd.to_numeric(e.MAX_DEPTH,errors="coerce")
e["sub_source"]=e.DATA_POINT_OF_CONTACT.fillna("unspecified contributor").str.rstrip(", ") + " / " + e.SOURCE.fillna("").astype(str)
e["bleaching_measure_original"]=e.PERCENT_BLEACHED.astype(str) + " (severity code " + e.BLEACHING_SEVERITY_CODE.astype(str) + ")"
e["bleaching_units"]="% of coral bleached as contributed to GCBE3 (number or range); severity code 0 none, 1 1-10%, 2 11-50%, 3 >50%"
e["percent_bleached"]=pd.to_numeric(e.PERCENT_BLEACHED,errors="coerce")
e["percent_bleached_definition"]=pd.Series("% of coral bleached as contributed (contributor's method)",index=e.index).where(e.percent_bleached.notna())
mid=pd.to_numeric(e["MID-POINT_OF_RANGE_(% BLEACHING)"],errors="coerce")
e["percent_bleached_converted"]=np.where(e.percent_bleached.isna(),mid,np.nan)
e["conversion_reference"]=pd.Series("GCBE3 database mid-point of reported range (Eakin et al. 2026 Suppl. Data 1)",index=e.index).where(e.percent_bleached_converted.notna())
#data type from what the database / cited studies document; 'other' = in-situ method not specified
TYPES={"Neal Cantin":("transect","AIMS in-water belt transects (Cantin et al.)"),
	#Angus Thompson (AIMS): 2 m / 5 m rows are MMP inshore reefs, 6 m rows LTMP offshore reefs (Agincourt, Arlington,
	#Davies, Swains ...), i.e. AIMS photo-transects; values are multiples of 1/1600 or 1/3000 and 10-50x below
	#co-located in-water surveys in 2016 (median 0.5% vs 8.5%), so they are most likely % of ALL benthic points that
	#are bleached coral (bleached cover as % of the seabed), not % of coral; mortality COMMENTS use % live coral cover
	"Angus Thompson":("transect","AIMS photo-transects: MMP inshore (2 m, 5 m) and LTMP offshore (6 m); value most likely bleached coral as % of all benthic points, NOT % of coral (inferred from value granularity and co-located surveys; verify with AIMS)"),
	"Alberto Rodriguez-Ramirez":("transect","XL Catlin Seaview Survey photo-transects (Global Reef Record)"),
	"Reef Check Australia":("transect","Reef Check Australia point-intercept transects"),
	"Laura Richardson":("transect","in-water transects, Lizard Island (Richardson et al. 2018 GCB)"),
	"Hugo B. Harrison":("transect","in-water transects on Coral Sea atolls (Harrison et al.)"),
	"Denise I. Perez":("transect","photoquadrats along a 300 m snorkel transect, Heron Island")}
dt=[TYPES.get(next((k for k in TYPES if str(c).startswith(k)),None),("other","in-situ survey, method not specified in GCBE3 database")) for c in e.DATA_POINT_OF_CONTACT]
e["data_type"]=[t[0] for t in dt]
e["method_detail"]=[t[1] for t in dt]
add(e,"eakin2026_gcbe3",coord_note="site position as contributed",
	date_note="GCBE3 in-situ record (QA code in source)")

#--- 8. EcoRRAP 2022, central GBR (Alvarez-Noriega et al. 2025): colony-level scores from photogrammetry plots,
#13 taxa; aggregated here per site and bleaching-survey date ---------------------------------------------------
c=pd.read_csv(RAW + "ecorrap_2022_alvareznoriega/2022-Bleaching-central-GBR-Latest/open-AIMS-2022-Bleaching-central-GBR-1d6bb8b/Data/bleaching_data.csv")
c["date"]=pd.to_datetime(c.Date_bleaching,format="%d/%m/%Y")
g=c.groupby(["Reef","Site","Zone","date"]).agg(lat=("lat","first"),lon=("long","first"),n=("Bleaching","size"),
	n1=("Bleaching",lambda s:(s==1).sum()),n24=("Bleaching",lambda s:s.between(2,4).sum()),n5=("Bleaching",lambda s:(s==5).sum()),
	n6=("Bleaching",lambda s:(s==6).sum())).reset_index()
g=set_date(g,g.date)
g["source_id"]="EcoRRAP2022_" + g.Site + "_" + g.date.dt.strftime("%Y%m%d")
g["site_id_source"]=g.Site
g["reef_or_site_name"]=g.Reef.map({"OCCH":"Chicken Reef","OCDA":"Davies Reef","OCLB":"Little Broadhurst Reef","PA":"Palm Islands"}).fillna(g.Reef) + " - " + g.Site
g["depth_m"]=np.where(g.Zone=="S",5.5,12.0)
g["bleaching_measure_original"]="colony counts score1/2-4/5/6=" + g[["n1","n24","n5","n6"]].astype(str).agg("/".join,axis=1)
g["bleaching_units"]="colony bleaching score (1 none, 2 1-50%, 3 51-95%, 4 96-100% of colony bleached, 5 partial mortality, 6 dead); counts per site"
g["percent_bleached"]=100*g.n24/(g.n-g.n6)
add(g,"ecorrap_2022_alvareznoriega",sub_source="EcoRRAP 2022",data_type="transect",
	method_detail="photogrammetry of 4 x 12 m x 6 m plots per site, colony-level scores for 13 taxa (EcoRRAP, AIMS)",
	coord_note="site position",date_note="bleaching survey date (Mar/Apr 2022); depth zone S 3-8 m / D 9-15 m (depth_m = zone mid-point)",
	percent_bleached_definition="% of live scored colonies (13 taxa) with bleaching score 2-4, of scores 1-5 (whole-colony mortality, score 6, excluded; partial mortality, score 5, is alive)")

#--- 9. Keppel Islands 2020 (Page et al. 2023): photo-transects, hard-coral points classified bleached / partially
#bleached / not bleached (AIMS LTMP photo-transect method); aggregated per station and survey month --------------
k=pd.read_excel(RAW + "aims_keppel_2020_page/Page_et_al_2022_Keppel_2020_Bleaching_Data.xlsx",sheet_name=" Prop HC bl data")
env=pd.read_excel(RAW + "aims_keppel_2020_page/Page_et_al_2022_Keppel_2020_Bleaching_Data.xlsx",sheet_name="Enviro")
env=env[env.Method=="Transect"].drop_duplicates(["REEF","DEPTH"]).set_index(["REEF","DEPTH"])
code={"Barren Island":"BAR","Halfway Island":"HAL","Maisey Bay":"NKI","Outer Rock":"OUT","Pumpkin":"PUM","Shelving Reef":"GKI"}
k["code"]=k.STATION_NAME.str.extract(r"^(.*?) \d")[0].map(code)
k["depth"]=k.STATION_NAME.str.extract(r"(Shallow|Deep)")[0]
s=k.groupby(["STATION_NAME","code","depth","MONTH"]).agg(B=("B","sum"),PB=("PB","sum"),NB=("NB","sum"),tot=("Totalcount","sum"),
	ntr=("TRANSECT","nunique")).reset_index()
s["lat"]=[env.Latitude.get((c_,d_),np.nan) for c_,d_ in zip(s.code,s.depth)]
s["lon"]=[env.Longitude.get((c_,d_),np.nan) for c_,d_ in zip(s.code,s.depth)]
s["year"]=2020
s["month"]=s.MONTH.map({"April":4,"June":6,"October":10})
assert s.month.notna().all(),s.MONTH.unique()
s["source_id"]="Keppel2020_" + s.STATION_NAME.str.replace(r"\s+","_",regex=True) + "_" + s.MONTH
s["site_id_source"]=s.STATION_NAME
s["reef_or_site_name"]=s.STATION_NAME
s["bleaching_measure_original"]="HC points bleached/partially bleached/not bleached=" + s[["B","PB","NB"]].astype(int).astype(str).agg("/".join,axis=1)
s["bleaching_units"]="counts of hard-coral points (photo-transects) classified bleached, partially bleached (pale) or not bleached"
s["percent_bleached"]=100*(s.B + s.PB)/s.tot
s["date_note"]=np.where(s.month==4,"April 2020 (peak of bleaching)","post-peak follow-up survey (" + s.MONTH + " 2020)")
s["post_peak"]=s.month!=4
add(s,"aims_keppel_2020_page",sub_source="Keppel 2020",data_type="transect",
	method_detail="photo-transects (AIMS LTMP method, Jonker et al. 2008), points on hard coral classified bleached/pale/not bleached; shallow/deep stations",
	coord_note="station position from the 'Enviro' sheet (matched by island code and depth)",
	percent_bleached_definition="% of hard-coral points bleached or partially bleached (pale)")

H=pd.concat(rows,ignore_index=True)
for c_ in ["year","month","day"]:
	H[c_]=pd.to_numeric(H[c_],errors="coerce").astype("Int64")
H["sub_source"]=H.sub_source.fillna("")
H["post_peak"]=H.post_peak.fillna(False).astype(bool)
dup=H.source_id.duplicated(keep=False)
print("Rows with non-unique source_id (suffix added): " + str(dup.sum()) + " " + str(H[dup].source.value_counts().to_dict()))
H.loc[dup,"source_id"]=H.source_id[dup] + "_" + H[dup].groupby("source_id").cumcount().astype(str)
assert H.source_id.is_unique
bad=~(H.lat.between(-30,-8) & H.lon.between(140,156))
print("Rows without a valid position: " + str(bad.sum()) + " " + str(H[bad].source_id.tolist()))
assert (bad & H.lat.notna()).sum()==0
H.to_csv("data/gbr/gbr_bleaching_harmonised.csv",index=False)
print("Harmonised: " + str(len(H)) + " rows -> data/gbr_bleaching_harmonised.csv")
print(H.groupby(["source","data_type","year"]).size().to_string())

#--- Provenance table ------------------------------------------------------------------------------------------------
def stats(src,sub=None):
	d=H[H.source==src]
	if sub is not None:
		d=d[d.sub_source.str.contains(sub,regex=False)]
	yrs=sorted(d.year.dropna().unique())
	return "-".join(str(y) for y in [yrs[0],yrs[-1]]) if len(yrs)>1 else (str(yrs[0]) if yrs else ""),d.site_id_source.nunique(),len(d)

S=[]
def src(name,dtype,years,nsites,nobs,access,lic,url,cit,downloaded,notes):
	S.append(dict(source=name,data_type=dtype,years=years,n_reefs_or_sites=nsites,n_obs=nobs,access=access,licence=lic,
		url_doi=url,citation=cit,downloaded=downloaded,notes=notes))
def harvested(name,key,dtype,notes,sub=None):
	y,ns,no=stats(key,sub)
	src(name,dtype,y,ns,no,"open",LIC[key],URL[key],CIT[key],"yes",notes)

harvested("AIMS aerial surveys 1998 and 2002 (Berkelmans et al. 2004)","berkelmans_aerial_1998_2002","aerial",
	"654 reefs (1998), 641 (2002) incl. sub-reefs; positions at 0.01 deg. Also in GCBD (Donner) as 5.5/30.5/75% and in Cantin et al. and Hughes et al. 2021 compilations (subsets).")
harvested("JCU aerial survey 2016 (Hughes et al. 2017/2018)","jcu_hughes2018_nature","aerial","1,156 reef scores; dates per reef from Cantin et al. compilation.",sub="aerial")
harvested("JCU in-water surveys 2016, 63 reefs (Hughes et al. 2018 Nature)","jcu_hughes2018_nature","transect",
	"Reef-mean % bleached; positions are reef positions from the aerial table; dates not given (Mar/Apr 2016).",sub="in-water")
harvested("JCU aerial survey 2017 (Hughes et al. 2019 NCC)","jcu_hughes2018_ncc","aerial","742 reef scores (2016 rows of the file duplicate the 2018 Nature data and are not used).")
harvested("Aerial survey 2020 (Hughes et al. 2021 Curr Biol)","hughes2021_mendeley","aerial",
	"1,036 reefs; 6 score classes (0-5) whose % ranges are not defined in the package -> no % conversion. Package also has 1998/2002/2016/2017 subsets (not re-used).")
for sub,dtype,note in [("AIMS aerial 2017","aerial","Townsville-Cairns, 71 reefs."),
	("AIMS2016_inwater","transect","AIMS 1 m belt transects, 3 habitats per reef, % colonies per bleaching class."),
	("AIMS2017_inwater","transect","As 2016."),
	("Baird2016_inwater","transect","Far North; only the converted 0-4 category is provided."),
	("Frade2016_inwater","transect","UQ deep-reef transects 5-40 m, colony counts per class."),
	("GBRMPA2016_inwater","other","GBRMPA RHIS (rapid visual, 5 m radius); % of living coral bleached."),
	("EoR201","other / citizen_science","Eye on the Reef RHIS (COTS control, rangers: other) and tourism-operator rapid monitoring (citizen_science), 2015-2017.")]:
	harvested("Cantin et al. 2021 compilation (NESP TWQ 5.7): " + sub,"nesp_twq_5_7_cantin",dtype,note,sub=sub)
harvested("GCBE3 database (Eakin et al. 2026), in-situ GBR/Coral Sea/Torres Strait 2014-2017","eakin2026_gcbe3","transect / other",
	"Contributors: AIMS (Cantin; Thompson MMP), XL Catlin, Reef Check Australia, TSRA, Richardson, Harrison (Coral Sea), Kennedy, Butler, Perez, Brodnicke, GBRMPA report. Aerial rows duplicate JCU/AIMS aerial data and are not used. Some AIMS rows likely duplicate the Cantin et al. in-water data.")
harvested("EcoRRAP 2022 central GBR (Alvarez-Noriega et al. 2025)","ecorrap_2022_alvareznoriega","transect",
	"Colony-level scores (13 taxa) aggregated to % colonies bleached per site; 26 sites, 4 reefs.")
harvested("Keppel Islands 2020 (Page et al. 2023)","aims_keppel_2020_page","transect",
	"Photo-transect points on hard coral; April (peak), June, October 2020; Keppel Islands only.")

#Found but not harvested / restricted
src("AIMS LTMP scuba search 'Agents of coral mortality' (bleaching as % of hard coral cover, classes 0, 0+, -1 1-5%, +1 6-10%, 2 11-30%, 3 31-50%, 4 51-75%, 5 76-100%)",
	"other (scuba search, categorical)","1989-present","~49 core reefs","","restricted (exclusive access period; request)","AIMS terms; negotiated",
	"https://apps.aims.gov.au/metadata/view/5b6f05b0-4ade-11dc-8f56-00008a07204e","Sweatman et al. LTMP status reports; Miller (2003) SOP 8","no",
	"Contact AIMS Data Centre adc@aims.gov.au (data manager LTMP). Highest-value restricted source: long, consistent reef-level bleaching time series.")
src("AIMS LTMP manta tow surveys (COTS and benthos)","manta_tow","1986-present","~64+ reefs per year","","restricted (exclusive access period; request)","AIMS terms; negotiated",
	"https://apps.aims.gov.au/metadata/view/5bb9a340-4ade-11dc-8f56-00008a07204e","Miller et al. SOP 9 (2019)","no",
	"Metadata lists COTS, live/dead/soft coral cover and visibility per tow; a bleaching field is not listed (ask whether per-tow bleaching categories exist). Only per-reef COTS summaries are open (data.aims.gov.au ltmp-exports). adc@aims.gov.au")
src("AIMS Marine Monitoring Program (inshore) photo-transects with bleaching","transect","2005-present","~30 inshore reefs","","request-only","AIMS/GBRMPA terms",
	"https://www.aims.gov.au/research-topics/monitoring-and-discovery/monitoring-great-barrier-reef/marine-monitoring-program","Thompson et al. MMP annual reports","no",
	"2014-2017 MMP bleaching values are included via GCBE3 (contact Angus Thompson). Other years on request (adc@aims.gov.au).")
src("AIMS aerial surveys 2022 and 2024 (Cantin et al.; GBRMPA/AIMS/CSIRO), reef-level scores","aerial","2022, 2024","~719 (2022), 1,080 (2024) reefs","",
	"report only (reef-level data not published); request","2024 report: not specified",
	"https://doi.org/10.25845/GSQ2-X012","Cantin NE, Nicholas J, Stella J (2024) Aerial surveys of the 2024 mass coral bleaching event on the GBR. AIMS","report PDF only",
	"2024 report has only a summary table (Table 1) and maps. Reef-level 2022/2024 (and 2025?) scores: request from Neal Cantin (AIMS) / GBRMPA Reef Health team.")
src("AIMS 2024 in-water colony-level bleaching severity (ML training/validation annotations)","other (photo-quadrat colony annotations)","2024","",
	"","open","not specified","https://data.gov.au/data/dataset/2ec3e4cc-3009-4510-9cc0-6c9202eed0d3",
	"AIMS 2024-25 bleaching response program; AIMS Bleaching ViT model","no",
	"Colony masks sub-sampled for ML training, no coordinates/dates in the CSVs -> not usable as site-level % bleached. The underlying AIMS 2024 in-water photo-transect survey results (3 x 50 m transects per site) should be requested from AIMS.")
src("Hughes et al. 2018 Ecology data paper: 2016 aerial scores + in-water ground truth (260 sites, 104 reefs)","aerial + transect","2016","104 reefs in-water","",
	"open (Wiley supplement; scripted download blocked)","no copyright restrictions (per abstract)","https://doi.org/10.1002/ecy.2092",
	"Hughes TP, Kerry JT, Simpson T (2018) Large-scale bleaching of corals on the Great Barrier Reef. Ecology 99:501","no",
	"Download Data S1 manually from the Wiley page and place it in data/raw/hughes2018_ecology/ (not parsed yet). Highest-value open transect source not yet harvested.")
src("GBRMPA Eye on the Reef / RHIS database (all years)","other / citizen_science","2009-present","thousands of surveys","","request-only","GBRMPA terms",
	"https://www.gbrmpa.gov.au/our-work/programs-and-projects/eye-on-the-reef","GBRMPA Eye on the Reef","no",
	"2015-2017 subset harvested via Cantin et al.; other years (incl. 2020, 2022, 2024) on request from GBRMPA (Eye on the Reef team).")
src("Reef Check Australia","transect (point-intercept, citizen science)","1997-present","~50 GBR sites","","open via Reef Check global (already in GCBD) / request","Reef Check terms",
	"https://www.reefcheckaustralia.org","Reef Check Australia","no",
	"ALL Coracle GBR population surveys are GCBD Reef_Check records (checked in 03). Post-2017 RCA data would need a request to Reef Check Australia.")
src("CoralWatch (UQ) Coral Health Chart","citizen_science (colour score)","2002-present","many reefs","","login (ALA BioCollect)","CoralWatch terms",
	"https://biocollect.ala.org.au/coralwatch","CoralWatch, University of Queensland","no",
	"Colour-chart brightness per colony, not % bleached; not in GCBD; no documented conversion.")
src("Global Coral Bleaching Database (van Woesik & Kratochwill 2022), BCO-DMO version","mixed","1980-2020","GBR: 2,246 records","","open","CC BY 4.0",
	"https://www.bco-dmo.org/dataset/773466","van Woesik R, Kratochwill C (2022) Sci Data 9:20","yes (reference only)",
	"Used in 03 only to identify which new observations already sit in GCBD (Donner 1998/2002 GBR records = aerial scores coded 5.5/30.5/75%).")
src("Coral Sea Marine Park reef health surveys (Parks Australia / JCU)","transect","2018-2024","Coral Sea reefs","","report / request","not specified",
	"https://data.gov.au/data/dataset/0131b68d-4f01-406f-ac6d-d68d4df12ba9","Hoey et al. Coral Sea Marine Park reef health reports","no",
	"Outside the GBR (Coral Sea ecoregion); reports only.")
src("Reef Life Survey photoquadrats / Edgar et al. 2026 (Dryad)","transect (photoquadrats)","2008-2024","476 Australian sites","","open","CC0",
	"https://doi.org/10.5061/dryad.xd2547dwf","Edgar et al. (2026) Unexpected system-wide resilience of Australian coral reefs","no",
	"Coral cover change, no bleaching measure.")
pd.DataFrame(S).to_csv("data/gbr/sources.csv",index=False)
print("Sources table: " + str(len(S)) + " rows -> data/sources.csv")
