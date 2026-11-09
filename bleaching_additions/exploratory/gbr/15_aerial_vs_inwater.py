import os
import sys
import numpy as np
import pandas as pd
import geopandas as gpd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

#Plan Stage 1c: are aerial scores (converted to % with the Eakin et al. 2026 mid-points) on the same scale as the
#in-water extent observations? Pairs every aerial reef score (02 harmonised, all aerial rows with a reef ID; 2020
#classes as 04) with in-water surveys of the same year and month +-1 (aerial surveys are at the peak, so in-water
#surveys a month later still count): Coracle Population-level GBR rows (extravars file, GCBD) and the new transect /
#RHIS site-months (04). Matching: in-water position inside the reef outline (GBRMPA/TS Features as 13, buffered by
#1 km) = "same reef"; looser alternative: within 5 km of the aerial position. Coracle rows with exactly the aerial %
#in the same month (the same record) are dropped. Each aerial score is compared with the mean of its in-water partners.
#Partners are also split by in-water depth (column depth: all / <= 6 m / > 6 m).
#Outputs: data/aerial_inwater_pairs.csv, tables printed, figs/aerial_vs_inwater.png (rows: in-water depth all / <= 6 m /
#> 6 m; columns: same reef / within 5 km; red: median and interquartile range of the in-water values). Run from inside bleaching_additions/exploratory/gbr/.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"../../..")
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()
MID={0:0.0,1:5.5,2:20.5,3:45.5,4:80.5}
RANGE={0:(0,1),1:(1,10),2:(10,30),3:(30,60),4:(60,100)}

#Aerial scores
H=pd.read_csv("../../data/gbr/gbr_bleaching_harmonised.csv",low_memory=False)
A=H[(H.data_type=="aerial")&H.site_id_source.notna()].copy()
sc=A.bleaching_measure_original.astype(str).str.extract(r"score (\d)")[0].astype(float)
A["cat"]=np.where(A.year==2020,sc.clip(upper=4),A.bleach_cat_0_4)
A=A[A["cat"].notna()]
A["cat"]=A["cat"].astype(int)
A["pct"]=A["cat"].map(MID)
A.loc[A.month.isna()&(A.year==1998),"month"]=3
A=A[A.month.notna()]
A["k"]=A.site_id_source.astype(str).str.replace(r"S$","",regex=True).str.lower()

#In-water references
C=pd.read_csv("/home/mkotz/Documents/projects/Coracle/bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv",low_memory=False)
C=C[(C.Bleaching_Level=="Population")&C.Ecoregion_Name.astype(str).str.contains("Great Barrier Reef")]
C=pd.DataFrame(dict(ref="Coracle (GCBD)",lat=C.Latitude_Degrees,lon=C.Longitude_Degrees,year=C.Date_Year,month=C.Date_Month,pct=C.Percent_Bleached,wdepth=C.Depth_m))
S=pd.read_csv("../../data/gbr/coracle_additions_surveys.csv")
S=S[S.survey_type.isin(["transect","rhis"])]
S=pd.DataFrame(dict(ref=S.survey_type.map({"transect":"Transect","rhis":"RHIS"}),lat=S.Latitude_Degrees,lon=S.Longitude_Degrees,
	year=S.Date_Year,month=S.Date_Month,pct=S.Percent_Bleached,wdepth=S.depth_m))
W=pd.concat([C,S],ignore_index=True).dropna(subset=["lat","lon","year","month","pct"])
W["wid"]=np.arange(len(W))

#Reef outlines (as 13), buffered by 1 km
G=gpd.read_file("../../data/gbr/raw/nesp_twq_5_7_cantin/nesp_twq_5_7_bleaching_surveys/BaseLayers/BaseLayers/TS_AIMS_NESP_Torres_Strait_Features_V1b_with_GBR_Features.shp")
G=G[G.LABEL_ID.notna()&(G.LABEL_ID!="99-000")]
G["k"]=G.LABEL_ID.str.lower()
reef=G[G.LEVEL_1=="Reef"].dissolve("k").geometry.to_crs(3577)
O=gpd.GeoDataFrame(dict(k=reef.index),geometry=reef.buffer(1000).values,crs=3577)
Wg=gpd.GeoDataFrame(W,geometry=gpd.points_from_xy(W.lon,W.lat),crs=4326).to_crs(3577)
inreef=gpd.sjoin(Wg[["wid","geometry"]],O,predicate="within")[["wid","k"]]

def pairs(how):
	if how=="same reef":
		P=A.merge(inreef,on="k").merge(W.drop(columns=["lat","lon"]),on="wid",suffixes=("","_w"))
	else:
		out=[]
		for y,a in A.groupby("year"):
			w=W[W.year==y]
			d=np.hypot((a.lat.values[:,None]-w.lat.values[None,:])*111.2,(a.lon.values[:,None]-w.lon.values[None,:])*111.2*np.cos(np.deg2rad(a.lat.values[:,None])))
			i,j=np.nonzero(d<=5)
			out.append(pd.concat([a.iloc[i].reset_index(drop=True),w.iloc[j].drop(columns=["lat","lon"]).add_suffix("_w").reset_index(drop=True)],axis=1))
		P=pd.concat(out).rename(columns={"wid_w":"wid","ref_w":"ref"})
	P=P[(P.year==P.year_w)&((P.month-P.month_w).abs()<=1)]
	P=P[~((P.ref=="Coracle (GCBD)")&(P.pct_w==P.pct)&(P.month==P.month_w))]
	return P.rename(columns={"wdepth_w":"wdepth"}).assign(match=how)

R=pd.concat([pairs("same reef"),pairs("within 5 km")],ignore_index=True)
#One value per aerial score: mean of its in-water partners; all partners and by in-water depth (<= 6 m as the
#transect/RHIS depth bands; aerial observers score the shallow reef flat / crest)
R["depth_class"]=np.where(R.wdepth<=6,"shallow","deep")
R=pd.concat([R.assign(depth="all"),R[R.depth_class=="shallow"].assign(depth="<= 6 m"),R[R.depth_class=="deep"].assign(depth="> 6 m")])
M=R.groupby(["depth","match","source_id"]).agg(cat=("cat","first"),pct=("pct","first"),year=("year","first"),inwater=("pct_w","mean"),
	n_w=("pct_w","size"),refs=("ref",lambda v:"; ".join(sorted(set(v))))).reset_index()
M.to_csv("data/aerial_inwater_pairs.csv",index=False)

for (dep,how),m in M.groupby(["depth","match"]):
	print("\n==",dep,how,": aerial scores with in-water partners",len(m),"; reefs",m.source_id.str.split("_").str[0].nunique())
	t=m.groupby("cat").inwater.describe(percentiles=[0.25,0.5,0.75])[["count","25%","50%","75%","mean"]]
	t["mid-point"]=pd.Series(MID)
	print(t.round(1).to_string())
	r=spearmanr(m.pct,m.inwater)
	print("Spearman",round(r.statistic,2),"; mean(aerial % - in-water %)",round((m.pct-m.inwater).mean(),1),
		"; median",round((m.pct-m.inwater).median(),1))
	print("by year:",m.groupby("year").apply(lambda d:f"n={len(d)} diff={np.mean(d.pct-d.inwater):.1f}").to_dict())
	print("by in-water source:",R[(R.match==how)&(R.depth==dep)].groupby("ref").apply(lambda d:f"n={len(d)} diff={np.mean(d.pct-d.pct_w):.1f} rho={spearmanr(d.pct,d.pct_w).statistic:.2f}").to_dict())

#Rows: in-water surveys of all depths / <= 6 m / > 6 m; columns: same reef / within 5 km
deps={"all":"all depths","<= 6 m":"≤ 6 m","> 6 m":"> 6 m"}
fig,axs=plt.subplots(3,2,figsize=(WIDTH*0.75,6.6),sharex=True,sharey=True)
for r,dep in enumerate(deps):
	for k,how in enumerate(["same reef","within 5 km"]):
		ax=axs[r,k]
		m=M[(M.depth==dep)&(M.match==how)]
		for c in range(5):
			v=m.inwater[m["cat"]==c]
			ax.add_patch(plt.Rectangle((c-0.4,RANGE[c][0]),0.8,RANGE[c][1]-RANGE[c][0],color="0.9",lw=0))
			ax.plot([c-0.4,c+0.4],[MID[c]]*2,color="k",lw=1)
			if len(v):
				ax.scatter(c+np.random.default_rng(c).uniform(-0.25,0.25,len(v)),v,s=4,color="#2a78d6",alpha=0.5,lw=0)
				ax.errorbar(c,v.median(),yerr=[[v.median()-v.quantile(0.25)],[v.quantile(0.75)-v.median()]],fmt="D",color="#c0392b",ms=4,lw=1,capsize=2,zorder=3)
			ax.text(c,103,"n=" + str(len(v)),ha="center",fontsize=6)
		ax.set_xticks(range(5))
		ax.set_xticklabels(["<1","1-10","10-30","30-60",">60"])
		if r==2:
			ax.set_xlabel("Aerial category (% bleached)")
		if r==0:
			ax.set_title(how,fontsize=7)
		if k==0:
			ax.set_ylabel("In-water bleaching (%)\n" + deps[dep])
		ax.set_ylim(-3,108)
		ax.spines[["top","right"]].set_visible(False)
for i,ax in enumerate(axs.ravel()):
	ax.text(-0.02,1.04,"abcdef"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
fig.tight_layout()
os.makedirs("figs",exist_ok=True)
fig.savefig("figs/aerial_vs_inwater.png",dpi=300)
print("Saved figs/aerial_vs_inwater.png")
