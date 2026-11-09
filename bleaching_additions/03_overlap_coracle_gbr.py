import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

#Overlap of the harmonised GBR observations (02) with the Coracle bleaching data and with the full GCBD.
#Coracle GBR rows: Ecoregion_Name containing "Great Barrier Reef" OR (inside the box 25S-9S, 142E-155E AND
#Country_Name == Australia; the box adds Coral Sea and Moreton Bay ecoregion rows, the country condition drops PNG).
#Reference sets:
#  coracle_panel  Final_Panel_Data_allDHW_01July.csv (Population level; the sample of the analyses)
#  coracle_all    Final_Combined_Data_all_levels_01July2026.csv (all bleaching levels)
#  coracle_allpop the Population-level rows of coracle_all (used for the value comparison: Colony-level % are not
#                 comparable)
#  gcbd           full GCBD (BCO-DMO), all GBR rows with their original Data_Source (Donner, Reef_Check, Safaie)
#For each new observation: distance to the nearest site of each set, and whether an observation of the set lies
#within 5 km (haversine) in the same year / same year-month. Same-year pairs within 5 km are compared on % bleached
#(new: percent_bleached, else percent_bleached_converted; the reference observation closest in time, then distance).
#Also flags possible duplicates between new sources (in-situ, same year-month, within 1 km).
#likely_in_coracle / likely_in_gcbd: same year-month record within 5 km with an identical % bleached.
#Outputs: data/gbr_bleaching_harmonised.csv (flags added), data/gbr_overlap_summary.csv, data/gbr_overlap_pairs.csv,
#data/coracle_gbr_counts.csv
#Run from inside gbr_external/: python 03_overlap_coracle.py

os.chdir(os.path.dirname(os.path.abspath(__file__)))
C="/home/mkotz/Documents/projects/Coracle/bleaching_data_final/"
assert os.path.exists(C + "Final_Panel_Data_allDHW_01July.csv"),"Coracle bleaching data not found at " + C
R=5.0
H=pd.read_csv("data/gbr/gbr_bleaching_harmonised.csv",low_memory=False)
H=H[[c for c in H.columns if not c.startswith(("coracle_","gcbd_","possible_dup","likely_in"))]]

def gbr(d,lat="Latitude_Degrees",lon="Longitude_Degrees"):
	return d[d.Ecoregion_Name.astype(str).str.contains("Great Barrier Reef") | (d[lat].between(-25,-9) & d[lon].between(142,155) & (d.Country_Name=="Australia"))].copy()

panel=gbr(pd.read_csv(C + "Final_Panel_Data_allDHW_01July.csv",low_memory=False))
allv=gbr(pd.read_csv(C + "Final_Combined_Data_all_levels_01July2026.csv",low_memory=False))
gc=pd.read_csv("data/gbr/raw/gcbd_bcodmo/global_bleaching_environmental.csv",low_memory=False,na_values=["nd"])
gc=gbr(gc)
gc=gc.rename(columns={"Percent_Bleaching":"Percent_Bleached"})

#Counts of the Coracle GBR selection
cnt=[]
for name,d in [("coracle_panel",panel),("coracle_all_levels",allv)]:
	for (eco,lev),x in d.groupby(["Ecoregion_Name","Bleaching_Level"],dropna=False):
		cnt.append(dict(set=name,ecoregion=eco,level=lev,n_obs=len(x),n_sites=x.Site_ID.nunique(),years=str(x.Date_Year.min()) + "-" + str(x.Date_Year.max())))
	cnt.append(dict(set=name,ecoregion="ALL",level="ALL",n_obs=len(d),n_sites=d.Site_ID.nunique(),years=str(d.Date_Year.min()) + "-" + str(d.Date_Year.max())))
for name,d in [("coracle_panel",panel),("coracle_all_levels",allv)]:
	src=d.Site_ID.map(gc.drop_duplicates("Site_ID").set_index("Site_ID").Data_Source).fillna("not in GCBD (e.g. MERMAID)")
	for s,n in src.value_counts().items():
		cnt.append(dict(set=name,ecoregion="ALL",level="GCBD Data_Source=" + s,n_obs=n,n_sites=d.Site_ID[src==s].nunique(),years=""))
for (s,lev),x in gc.groupby(["Data_Source","Bleaching_Level"],dropna=False):
	cnt.append(dict(set="gcbd_bcodmo",ecoregion="ALL",level=str(lev) + " / " + s,n_obs=len(x),n_sites=x.Site_ID.nunique(),years=str(x.Date_Year.min()) + "-" + str(x.Date_Year.max())))
cnt=pd.DataFrame(cnt)
cnt.to_csv("data/gbr/coracle_gbr_counts.csv",index=False)
print(cnt.to_string(index=False))

def hav(lat1,lon1,lat2,lon2):
	#km; lat1/lon1 (n,1), lat2/lon2 (1,m)
	p1,p2=np.radians(lat1),np.radians(lat2)
	a=np.sin((p2-p1)/2)**2 + np.cos(p1)*np.cos(p2)*np.sin(np.radians(lon2-lon1)/2)**2
	return 2*6371.0*np.arcsin(np.sqrt(a))

ok=H.lat.notna().values
lat=H.lat.values[:,None]
lon=H.lon.values[:,None]
pairs=[]
for name,d,idcol in [("coracle_panel",panel,"Site_ID"),("coracle_all",allv,"Site_ID"),("coracle_allpop",allv[allv.Bleaching_Level=="Population"],"Site_ID"),("gcbd",gc,"Site_ID")]:
	sites=d.drop_duplicates(idcol)
	D=hav(lat,lon,sites.Latitude_Degrees.values[None,:],sites.Longitude_Degrees.values[None,:])
	D[~ok]=np.nan
	j=np.nanargmin(np.where(np.isnan(D),np.inf,D),axis=1)
	H[name + "_nearest_site_km"]=np.where(ok,D[np.arange(len(H)),j],np.nan).round(2)
	H[name + "_nearest_site_id"]=np.where(ok,sites[idcol].values[j],np.nan)
	H[name + "_site_within5km"]=np.where(ok,H[name + "_nearest_site_km"]<=R,np.nan)
	#observation-level checks
	Do=hav(lat,lon,d.Latitude_Degrees.values[None,:],d.Longitude_Degrees.values[None,:])
	near=(Do<=R) & ok[:,None]
	sy=near & (H.year.values[:,None]==d.Date_Year.values[None,:])
	sm=sy & (H.month.values[:,None]==d.Date_Month.values[None,:])
	H[name + "_obs_same_year_5km"]=np.where(ok,sy.any(axis=1),np.nan)
	H[name + "_obs_same_ym_5km"]=np.where(ok,sm.any(axis=1),np.nan)
	if name=="gcbd":
		H["gcbd_same_year_5km_sources"]=[";".join(sorted(set(d.Data_Source.values[r]))) if r.any() else "" for r in sy]
	#pairs: reference observation closest in time (month), then distance
	new_val=H.percent_bleached.fillna(H.percent_bleached_converted).values
	for i in np.where(sy.any(axis=1))[0]:
		k=np.where(sy[i])[0]
		dm=np.abs(d.Date_Month.values[k]-H.month.values[i]) if pd.notna(H.month.values[i]) else np.zeros(len(k))
		dm=np.minimum(dm,12-dm)
		dm=np.where(np.isnan(dm.astype(float)),99,dm)
		kk=k[np.lexsort((Do[i,k],dm))[0]]
		r=d.iloc[kk]
		pairs.append(dict(reference=name,source=H.source.values[i],sub_source=H.sub_source.values[i],data_type=H.data_type.values[i],
			source_id=H.source_id.values[i],year=H.year.values[i],month=H.month.values[i],new_measure=H.bleaching_measure_original.values[i],
			new_percent=new_val[i],new_percent_is_converted=pd.isna(H.percent_bleached.values[i]) and pd.notna(new_val[i]),
			ref_site_id=r.Site_ID,ref_year=r.Date_Year,ref_month=r.Date_Month,ref_percent=r.Percent_Bleached,
			ref_level=r.get("Bleaching_Level",np.nan),ref_data_source=r.get("Data_Source",np.nan),dist_km=round(Do[i,kk],2)))
P=pd.DataFrame(pairs)
P.to_csv("data/gbr/gbr_overlap_pairs.csv",index=False)

#Possible duplicates between new sources: in-situ (not aerial), same year-month, within 1 km, different source/sub-source
ins=np.where(ok & (H.data_type!="aerial").values)[0]
Di=hav(lat[ins],lon[ins],H.lat.values[ins][None,:],H.lon.values[ins][None,:])
key=(H.source + "|" + H.sub_source.fillna("")).values[ins]
same=(Di<=1) & (H.year.values[ins][:,None]==H.year.values[ins][None,:]) & (H.month.values[ins][:,None]==H.month.values[ins][None,:]) & (key[:,None]!=key[None,:])
H["possible_dup_other_source"]=""
H.loc[H.index[ins],"possible_dup_other_source"]=[";".join(sorted(set(key[r]))) for r in same]
#Likely already in Coracle / GCBD: a same-year-month Population-level Coracle (or GCBD) record within 5 km with the
#same % bleached (difference < 0.05 percentage points)
for ref,col in [("coracle_allpop","likely_in_coracle"),("gcbd","likely_in_gcbd")]:
	q=P[(P.reference==ref)&(P.month==P.ref_month)&((P.new_percent-P.ref_percent).abs()<0.05)&~P.new_percent_is_converted.astype(bool)]
	H[col]=H.source_id.isin(q.source_id)
H.to_csv("data/gbr/gbr_bleaching_harmonised.csv",index=False)

#Summary per source / sub-source / data type / year
H["site_key"]=H.site_id_source.fillna(H.lat.round(3).astype(str) + "," + H.lon.round(3).astype(str))
S=[]
for (s,sub,dt,y),x in H.groupby(["source","sub_source","data_type","year"],dropna=False):
	row=dict(source=s,sub_source=sub,data_type=dt,year=y,n_obs=len(x),n_sites=x.site_key.nunique(),
		n_with_percent=int(x.percent_bleached.notna().sum()),n_with_converted=int(x.percent_bleached_converted.notna().sum()),
		n_new_no_coracle_site_5km=int((x.coracle_all_site_within5km==0).sum()),
		n_sites_new=x.site_key[x.coracle_all_site_within5km==0].nunique(),
		n_coracle_panel_site_5km=int((x.coracle_panel_site_within5km==1).sum()),
		n_coracle_panel_same_year_5km=int((x.coracle_panel_obs_same_year_5km==1).sum()),
		n_coracle_panel_same_ym_5km=int((x.coracle_panel_obs_same_ym_5km==1).sum()),
		n_coracle_all_same_year_5km=int((x.coracle_all_obs_same_year_5km==1).sum()),
		n_coracle_all_same_ym_5km=int((x.coracle_all_obs_same_ym_5km==1).sum()),
		n_gcbd_same_year_5km=int((x.gcbd_obs_same_year_5km==1).sum()),
		gcbd_same_year_sources=";".join(sorted(set(";".join(x.gcbd_same_year_5km_sources.fillna("")).split(";"))-{""})),
		n_possible_dup_other_new_source=int((x.possible_dup_other_source.fillna("")!="").sum()))
	for ref in ["coracle_allpop","gcbd"]:
		p=P[(P.reference==ref)&(P.source==s)&(P.sub_source.fillna("")==("" if pd.isna(sub) else sub))&(P.year==y)&(P.data_type==dt)].dropna(subset=["new_percent","ref_percent"])
		row["pairs_" + ref]=len(p)
		if len(p):
			row["mean_new_" + ref]=round(p.new_percent.mean(),1)
			row["mean_ref_" + ref]=round(p.ref_percent.mean(),1)
			row["median_absdiff_" + ref]=round((p.new_percent-p.ref_percent).abs().median(),1)
			row["spearman_" + ref]=round(spearmanr(p.new_percent,p.ref_percent).statistic,2) if len(p)>=5 and p.new_percent.nunique()>1 and p.ref_percent.nunique()>1 else np.nan
			row["frac_equal_" + ref]=round((np.abs(p.new_percent-p.ref_percent)<0.05).mean(),2)
	S.append(row)
S=pd.DataFrame(S)
S.to_csv("data/gbr/gbr_overlap_summary.csv",index=False)
pd.set_option("display.width",250)
pd.set_option("display.max_columns",40)
print(S.to_string(index=False))
#Compact summary over sub-sources: per source, data type and year
agg={c:"sum" for c in S.columns if c.startswith("n_") and c!="n_sites" and c!="n_sites_new"}
B=H.groupby(["source","data_type","year"],dropna=False).agg(n_sites=("site_key","nunique")).join(
	H[H.coracle_all_site_within5km==0].groupby(["source","data_type","year"],dropna=False).agg(n_sites_new=("site_key","nunique")))
B=S.groupby(["source","data_type","year"],dropna=False).agg(agg).join(B).reset_index()
for ref,ym in [("coracle_allpop",False),("coracle_allpop",True),("gcbd",False)]:
	q=P[P.reference==ref].dropna(subset=["new_percent","ref_percent"])
	if ym:
		q=q[q.month==q.ref_month]
		ref=ref + "_ym"
	q=q.groupby(["source","data_type","year"])
	if len(q)==0:
		continue
	B=B.merge(q.apply(lambda p: pd.Series({"pairs_" + ref:len(p),"mean_new_" + ref:round(p.new_percent.mean(),1),"mean_ref_" + ref:round(p.ref_percent.mean(),1),
		"spearman_" + ref:round(spearmanr(p.new_percent,p.ref_percent).statistic,2) if len(p)>=5 and p.new_percent.nunique()>1 and p.ref_percent.nunique()>1 else np.nan}),include_groups=False).reset_index(),
		on=["source","data_type","year"],how="left")
B.to_csv("data/gbr/gbr_overlap_summary_by_source.csv",index=False)
print(B[["source","data_type","year","n_obs","n_sites","n_new_no_coracle_site_5km","n_sites_new","n_coracle_panel_site_5km","n_coracle_panel_same_year_5km",
	"n_coracle_all_same_year_5km","n_coracle_all_same_ym_5km","n_gcbd_same_year_5km","pairs_coracle_allpop","mean_new_coracle_allpop","mean_ref_coracle_allpop","spearman_coracle_allpop","pairs_coracle_allpop_ym","mean_new_coracle_allpop_ym","mean_ref_coracle_allpop_ym","spearman_coracle_allpop_ym"]].to_string(index=False))

#Are the 1998/2002 aerial scores the GCBD 'Donner' GBR records? Category vs GCBD % of the nearest same-year record
q=P[(P.reference=="gcbd")&(P.source=="berkelmans_aerial_1998_2002")].merge(H[["source_id","bleach_cat_0_4"]],on="source_id")
print("Aerial 1998/2002 category (rows) vs GCBD % bleached of nearest same-year record within 5 km (columns), by GCBD Data_Source:")
for s_,x in q.groupby("ref_data_source"):
	print(s_)
	print(pd.crosstab(x.bleach_cat_0_4,x.ref_percent.round(1)).to_string())
print(H.groupby(["source","sub_source"]).agg(likely_in_coracle=("likely_in_coracle","sum"),likely_in_gcbd=("likely_in_gcbd","sum")).query("likely_in_coracle>0 or likely_in_gcbd>0"))
tot=H.groupby("data_type").agg(n_obs=("source_id","size"),new=("coracle_all_site_within5km",lambda v:(v==0).sum()),
	same_year=("coracle_all_obs_same_year_5km",lambda v:(v==1).sum()),gcbd_same_year=("gcbd_obs_same_year_5km",lambda v:(v==1).sum()))
print(tot)
