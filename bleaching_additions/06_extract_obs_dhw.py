import os
import sys
import numpy as np
import pandas as pd
import xarray as xr
from scipy.spatial import cKDTree

#Observed CoralTemp DHW for every bleaching-observation source (HPC; replaces the per-folder extraction scripts of
#gbr_external/05, hawaii_external/03, nwpacific_external/03, Atlantic_external/03, noaa_crw_external/03 and
#mermaid_topup/02, whose outputs it reproduces): monthly maximum DHW of the survey month at the survey's nearest forecast
#location, from the observed monthly DHW at all forecast locations (22_obs_dhw_pixels.py), as for the validation surveys
#of 26 (reproduces the Coracle panel's dhw: r = 0.999), plus lags -6..5 months (dhw_lag<k> = DHW k months after the
#survey month; lags -6..-1 give the post-peak rule of additions_utils.py).
#Sources (nearest forecast location within a box with a planar distance, as originally; NOAA CRW: global k-d tree on the sphere):
# hawaii    data/hawaii/hcbc_harmonised.csv          -> data/hawaii/hcbc_obs_dhw.csv (Hawaii box)
# nwpacific data/nwpacific/nwp_harmonised.csv        -> data/nwpacific/nwp_obs_dhw.csv (NW Pacific box)
# atlantic  data/atlantic/atl_harmonised.csv         -> data/atlantic/atl_obs_dhw.csv (Atlantic box)
# noaa_crw  data/noaa_crw/noaa_harmonised.csv (rows not in Coracle or the other additions) -> data/noaa_crw/noaa_obs_dhw.csv
# gbr       data/gbr/coracle_additions_surveys.csv (coord_id of 04) -> data/gbr/coracle_additions_dhw.csv, with the
#           post-peak rule: post_peak = maximum DHW of the previous 6 months >= 4 and DHW below half of it; keep = not
#           post-peak and >= 2 such site-months at the Site_ID (Keppel 2020 follow-up rounds already excluded in 04)
# gbr_all   every harmonised GBR observation with a position (GBR box), for exploratory/gbr/08's summary tables ->
#           data/gbr/harmonised_obs_dhw.csv; rows without a survey month (part of the 1998/2002 aerial scores, JCU 2016
#           in-water reefs; surveyed Mar/Apr at the bleaching peak) get the January-April maximum (dhw_basis "Jan-Apr max")
# fiji      data/fiji/fiji_surveys.csv (coord_id of 04) -> data/fiji/fiji_obs_dhw.csv (row-aligned: DHW, lags -6..-1, peak6,
#           post_peak, keep = not post-peak; the sites are Coracle sites with other surveys)
#Usage (HPC, python env as CLAUDE.md; after copying the inputs, see run_pipeline.sh): python 06_extract_obs_dhw.py [source ...|all]
#(all = every source except gbr_all). Copy the outputs back.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"..")
from coracle_utils import PIXEL_DIR
from additions_utils import DHW_LAGS,PEAK_LAGS,peak6,post_peak

ALL=["hawaii","nwpacific","atlantic","noaa_crw","gbr","fiji"]
args=sys.argv[1:] or ["all"]
SOURCES=[x for a in args for x in (ALL if a=="all" else [a])]
assert set(SOURCES)<=set(ALL + ["gbr_all"]),SOURCES
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc").obs for p in range(1,9)],dim="coord_id")
months=pd.DatetimeIndex(O.month.values).to_period("M")
V=O.values
cindex=O.get_index("coord_id")
P0=pd.read_csv("../data/pixel_map.csv",usecols=["coord_id","coord_lat","coord_lon"])
BOX={"hawaii":lambda P:P.coord_lat.between(15,32)&((P.coord_lon<-150)|(P.coord_lon>170)),
	"nwpacific":lambda P:P.coord_lat.between(-12,46)&P.coord_lon.between(95,180),
	"atlantic":lambda P:P.coord_lat.between(-30,40)&P.coord_lon.between(-100,20),
	"gbr_all":lambda P:P.coord_lat.between(-30,-5)&P.coord_lon.between(138,160)}
FILES={"hawaii":("data/hawaii/hcbc_harmonised.csv","data/hawaii/hcbc_obs_dhw.csv"),
	"nwpacific":("data/nwpacific/nwp_harmonised.csv","data/nwpacific/nwp_obs_dhw.csv"),
	"atlantic":("data/atlantic/atl_harmonised.csv","data/atlantic/atl_obs_dhw.csv"),
	"noaa_crw":("data/noaa_crw/noaa_harmonised.csv","data/noaa_crw/noaa_obs_dhw.csv"),
	"gbr":("data/gbr/coracle_additions_surveys.csv","data/gbr/coracle_additions_dhw.csv"),
	"gbr_all":("data/gbr/gbr_bleaching_harmonised.csv","data/gbr/harmonised_obs_dhw.csv"),
	"fiji":("data/fiji/fiji_surveys.csv","data/fiji/fiji_obs_dhw.csv")}

def extract(ic,year,month,lag=0):
	"""DHW at location index ic (-1: none) in year-month + lag; NaN where the location, date or observation is missing."""
	ok=(ic>=0)&np.isfinite(year)&np.isfinite(month)
	v=np.full(len(ic),np.nan)
	t=pd.PeriodIndex.from_fields(year=year[ok].astype(int),month=month[ok].astype(int),freq="M")
	it=months.get_indexer(t+lag)
	sel=np.flatnonzero(ok)[it>=0]
	v[sel]=V[it[it>=0],ic[sel]]
	return v

def nearest_box(lat,lon,P,chunk=None):
	"""Nearest location in P (planar distance with longitudes mod 360) -> coord_id, km; chunked for large inputs."""
	cid=np.full(len(lat),-1)
	km=np.full(len(lat),np.nan)
	plon=P.coord_lon.values%360
	for i in np.array_split(np.arange(len(lat)),max(1,len(lat)//(chunk or len(lat) or 1))):
		d=np.hypot((lat[i,None]-P.coord_lat.values[None,:])*111.2,((lon[i,None]%360)-plon[None,:])*111.2*np.cos(np.deg2rad(lat[i,None])))
		cid[i]=P.coord_id.values[d.argmin(1)]
		km[i]=d.min(1)
	return cid,km

def nearest_sphere(lat,lon,P):
	"""Exact nearest location on the sphere (3-D unit vectors) -> coord_id, great-circle km."""
	uv=lambda la,lo:np.c_[np.cos(np.deg2rad(la))*np.cos(np.deg2rad(lo)),np.cos(np.deg2rad(la))*np.sin(np.deg2rad(lo)),np.sin(np.deg2rad(la))]
	d,i=cKDTree(uv(P.coord_lat.values,P.coord_lon.values)).query(uv(lat,lon))
	return P.coord_id.values[i],2*6371*np.arcsin(np.clip(d/2,0,1))

def lags(out,ic,year,month,lag_list,name0="dhw"):
	for lag in lag_list:
		out[name0 if lag==0 else "dhw_lag" + str(lag)]=extract(ic,year.astype(float),month.astype(float),lag)

for src in SOURCES:
	fin,fout=FILES[src]
	if src in ["hawaii","nwpacific","atlantic","noaa_crw"]:
		H=pd.read_csv(fin,low_memory=False)
		if src=="noaa_crw":
			H=H[~H.in_coracle&~H.in_additions].reset_index(drop=True)
			cid,km=nearest_sphere(H.lat.values,H.lon.values,P0[P0.coord_id.isin(cindex)])
		else:
			cid,km=nearest_box(H.lat.values,H.lon.values,P0[BOX[src](P0)])
		out=H[["source_id"]].copy()
		out["coord_id"]=cid
		out["coord_km"]=km
		lags(out,cindex.get_indexer(out.coord_id),H.year.values,H.month.values,DHW_LAGS)
	elif src=="gbr":
		S=pd.read_csv(fin)
		out=S[["Site_ID","source_id","coord_id","Date_Year","Date_Month"]].copy()
		lags(out,cindex.get_indexer(S.coord_id),S.Date_Year.values,S.Date_Month.values,DHW_LAGS)
		out["peak6"]=peak6(out)
		out["post_peak"]=post_peak(out.dhw,out.peak6)
		n=out[~out.post_peak].groupby("Site_ID").size()
		out["keep"]=~out.post_peak&out.Site_ID.map(n).ge(2).fillna(False).values
		print("GBR post-peak site-months:",int(out.post_peak.sum()),"; kept:",int(out.keep.sum()),"of",len(out))
	elif src=="gbr_all":
		H=pd.read_csv(fin,low_memory=False,usecols=["source_id","lat","lon","year","month"])
		out=H[["source_id"]].copy()
		out["coord_id"]=-1
		out["coord_km"]=np.nan
		ok=H.lat.notna().values
		cid,km=nearest_box(H.lat.values[ok],H.lon.values[ok],P0[BOX[src](P0)],chunk=2000)
		out.loc[ok,"coord_id"]=cid
		out.loc[ok,"coord_km"]=km
		ic=np.where(out.coord_id.values>=0,cindex.get_indexer(out.coord_id),-1)
		y=H.year.values.astype(float)
		out["dhw"]=extract(ic,y,H.month.values.astype(float))
		out["dhw_basis"]=np.where(H.month.notna(),"survey month","")
		nomonth=H.month.isna().values&np.isfinite(y)
		jan_apr=np.nanmax(np.stack([extract(ic,y,np.full(len(y),m)) for m in range(1,5)]),axis=0)
		out.loc[nomonth,"dhw"]=jan_apr[nomonth]
		out.loc[nomonth,"dhw_basis"]="Jan-Apr max"
	elif src=="fiji":
		S=pd.read_csv(fin)
		out=S[["Site_ID","Date_Year","Date_Month"]].copy()
		lags(out,cindex.get_indexer(S.coord_id),S.Date_Year.values,S.Date_Month.values,[0]+PEAK_LAGS,name0="DHW")
		out["peak6"]=peak6(out)
		out["post_peak"]=post_peak(out.DHW,out.peak6)
		out["keep"]=~out.post_peak
	out.to_csv(fout,index=False)
	v=out["DHW" if src=="fiji" else "dhw"]
	print(src,": rows",len(out),"; with DHW",int(v.notna().sum()),"; saved",fout,flush=True)
