import numpy as np
import pandas as pd
import glob
from coracle_utils import *

#ROC area of forecast DHW exceedance (cell level, forecast probability = fraction of members 0-24 reaching
#the threshold) from the probability histograms of 23_hindcast_counts.py, globally (all regions), per lead
#month and stratum of target month: each El Nino window (ONI events extended by 6 months, as 24), all
#El Nino windows, non-El Nino. Climatological reference: per-cell calendar-month frequency (1985-2024).
#95% intervals by resampling target months within each stratum. Also the global % of cells with forecast
#"yes" (>= 50% of members) and observed exceedance for every initialization and lead (panel a of 33).

D=OUT_DIR + "skill/"
nboot=500
rng=np.random.default_rng(1)
H=hindcast_only(pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D + "roc_hist_*.parquet"))]))
H=H.groupby(["target","lead_month","threshold","source","bin"])[["pos","neg"]].sum().reset_index()

windows={"1997/98":("1996-11","1998-11"),"2009/10":("2009-01","2010-10"),"2015/16":("2014-05","2016-11"),"2023/24":("2022-11","2024-10")}
t=pd.DatetimeIndex(H.target).to_period("M")
H["stratum"]="non-El Nino"
for k,(a,b) in windows.items():
	H.loc[(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")),"stratum"]="El Nino " + k

def roc_area(pos,neg):
	"""ROC area from counts per ordered probability bin (ties within a bin count half)."""
	neg_below=np.concatenate([[0],np.cumsum(neg)[:-1]])
	return (pos*(neg_below+0.5*neg)).sum()/(pos.sum()*neg.sum())

rows=[]
for (thr,src,lead),d in H.groupby(["threshold","source","lead_month"]):
	#Counts per target month and bin: P (positives), N (negatives), months x bins
	P=d.pivot_table(index="target",columns="bin",values="pos",aggfunc="sum",fill_value=0).sort_index(axis=1)
	N=d.pivot_table(index="target",columns="bin",values="neg",aggfunc="sum",fill_value=0).reindex(index=P.index,columns=P.columns,fill_value=0)
	st=d.drop_duplicates("target").set_index("target").stratum.reindex(P.index)
	strata={k:(st==k).values for k in st.unique()}
	strata["El Nino"]=st.str.startswith("El Nino").values
	strata["All"]=np.ones(len(st),bool)
	for k,m in strata.items():
		Pm,Nm=P.values[m],N.values[m]
		W=np.stack([np.bincount(rng.integers(0,m.sum(),m.sum()),minlength=m.sum()) for i in range(nboot)])
		Pb,Nb=W@Pm,W@Nm
		B=[roc_area(Pb[i],Nb[i]) for i in range(nboot)]
		rows.append(dict(threshold=thr,source=src,lead_month=lead,stratum=k,n_months=int(m.sum()),
			auc=roc_area(Pm.sum(0),Nm.sum(0)),auc_lo=np.quantile(B,0.025),auc_hi=np.quantile(B,0.975)))
R=pd.DataFrame(rows)
R.to_csv(D + "dhw_roc.csv",index=False)
pd.set_option("display.width",250)
print(R[(R.threshold==4)&(R.lead_month.isin([1,4,7]))].pivot_table(index=["stratum"],columns=["source","lead_month"],values="auc").round(3))

#Global % of cells with forecast "yes" and observed exceedance, per initialization and lead
C=hindcast_only(pd.concat([pd.read_parquet(f,columns=["init","lead_month","target","ens","threshold","n","obs_yes","fc_yes"])
	for f in sorted(glob.glob(D + "counts_*.parquet"))]))
C=C[C.ens=="m25"].groupby(["init","lead_month","target","threshold"])[["n","obs_yes","fc_yes"]].sum().reset_index()
C["fc_pct"]=100*C.fc_yes/C.n
C["obs_pct"]=100*C.obs_yes/C.n
C.to_csv(D + "global_pct_by_init.csv",index=False)
