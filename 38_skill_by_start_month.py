import glob
import numpy as np
import pandas as pd
from coracle_utils import hindcast_only
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skillplots import leads,regions,rlab,rcol
apply_figstyle()

#Forecast skill stratified by the calendar month of INITIALIZATION (start month), e.g. to see the boreal-spring
#ENSO predictability barrier. Versions of Fig. 1b and 1c with one panel per start month (3 x 4):
# anomcorr_by_start_month: anomaly correlation of the regional % of cells with DHW >= 4 (member median vs
#    observed) across the ~41 initializations of each start month, per lead, globally and per region (as Fig. 1b).
#    Anomalies as 24 (each series minus its own target-calendar-month/lead mean; for a fixed start month and lead
#    the target month is fixed, so this is the mean over years). Blank where the region's observed % never reaches
#    10% for that start month and lead (as 24).
# dhw_roc_by_start_month: ROC area of forecast DHW >= 4 (cell level), all / El Nino / non-El Nino TARGET months,
#    per start month (as Fig. 1c and 32); dashed = climatology; 95% intervals by resampling target months.
#Run locally on copies of 24's regional_pct_timeseries.csv and 23's roc_hist_<year>.parquet (data/skill/).

D="data/skill/"
months=["Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"]
MIN_OBS_PCT=10
rng=np.random.default_rng(1)
nboot=500

#### Anomaly correlation by start month ####
T=hindcast_only(pd.read_csv(D + "regional_pct_timeseries.csv",parse_dates=["init","target"]))
T=T[T.threshold==4].dropna(subset=["fc_median_anom","obs_pct_anom"])
T["start"]=T.init.dt.month
rows=[]
for (r,s,l),g in T.groupby(["region","start","lead_month"]):
	ok=g.obs_pct.max()>=MIN_OBS_PCT
	rows.append(dict(region=r,start_month=s,lead_month=l,n_inits=len(g),max_obs_pct=g.obs_pct.max(),
		anom_corr=np.corrcoef(g.fc_median_anom,g.obs_pct_anom)[0,1] if ok else np.nan))
A=pd.DataFrame(rows)
A.to_csv(D + "anomcorr_by_start_month.csv",index=False)

#### DHW ROC area by start month ####
def roc_area(pos,neg):
	"""ROC area from counts per ordered probability bin (ties within a bin count half); as 32."""
	neg_below=np.concatenate([[0],np.cumsum(neg)[:-1]])
	return (pos*(neg_below+0.5*neg)).sum()/(pos.sum()*neg.sum())

H=hindcast_only(pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D + "roc_hist/roc_hist_*.parquet"))]))
H=H[H.threshold==4].groupby(["init","target","lead_month","source","bin"])[["pos","neg"]].sum().reset_index()
windows=[("1996-11","1998-11"),("2009-01","2010-10"),("2014-05","2016-11"),("2022-11","2024-10")]
t=pd.DatetimeIndex(H.target).to_period("M")
H["elnino"]=np.any([(t>=pd.Period(a,"M"))&(t<=pd.Period(b,"M")) for a,b in windows],axis=0)
H["start"]=pd.DatetimeIndex(H.init).month
rows=[]
for (s,src,l),d in H.groupby(["start","source","lead_month"]):
	P=d.pivot_table(index="target",columns="bin",values="pos",aggfunc="sum",fill_value=0).sort_index(axis=1)
	N=d.pivot_table(index="target",columns="bin",values="neg",aggfunc="sum",fill_value=0).reindex(index=P.index,columns=P.columns,fill_value=0)
	el=d.drop_duplicates("target").set_index("target").elnino.reindex(P.index).values
	for k,m in [("All",np.ones(len(el),bool)),("El Nino",el),("non-El Nino",~el)]:
		Pm,Nm=P.values[m],N.values[m]
		W=np.stack([np.bincount(rng.integers(0,m.sum(),m.sum()),minlength=m.sum()) for i in range(nboot)])
		Pb,Nb=W@Pm,W@Nm
		B=[roc_area(Pb[i],Nb[i]) for i in range(nboot)]
		rows.append(dict(start_month=s,source=src,lead_month=l,stratum=k,n_months=int(m.sum()),
			auc=roc_area(Pm.sum(0),Nm.sum(0)),auc_lo=np.nanquantile(B,0.025),auc_hi=np.nanquantile(B,0.975)))
R=pd.DataFrame(rows)
R.to_csv(D + "dhw_roc_by_start_month.csv",index=False)

pd.set_option("display.width",250)
print("Anomaly correlation, lead 4")
print(A[A.lead_month==4].pivot(index="region",columns="start_month",values="anom_corr").round(2).to_string())
print("DHW ROC area, forecast, lead 4")
print(R[(R.lead_month==4)&(R.source=="fc")].pivot(index="stratum",columns="start_month",values="auc").round(3).to_string())

#### Figures ####
def month_grid():
	fig,axs=plt.subplots(3,4,figsize=(WIDTH,6.2),sharex=True,sharey=True)
	for i,ax in enumerate(axs.ravel()):
		ax.set_title(months[i] + " start",fontsize=7,pad=3)
		ax.set_xticks(leads)
		ax.spines[["top","right"]].set_visible(False)
		ax.grid(axis="y",color="0.92",lw=0.5)
	for ax in axs[-1]:
		ax.set_xlabel("Forecast lead month")
	return fig,axs

fig,axs=month_grid()
for i,ax in enumerate(axs.ravel()):
	for k in ["Global"]+regions:
		d=A[(A.region==k)&(A.start_month==i+1)].sort_values("lead_month")
		ax.plot(d.lead_month,d.anom_corr,color="k" if k=="Global" else rcol[k],lw=1.5 if k=="Global" else 1.0,
			marker="o",ms=1.8,label="Global" if k=="Global" else rlab[k],zorder=3 if k=="Global" else 2)
	ax.set_ylim(-0.2,1.02)
for ax in axs[:,0]:
	ax.set_ylabel("Anomaly correlation\n(% cells DHW ≥ 4)")
h,l=axs[0,0].get_legend_handles_labels()
fig.legend(h,l,loc="upper center",ncol=7,frameon=False,fontsize=6,columnspacing=0.8,handlelength=1.5)
fig.tight_layout(rect=(0,0,1,0.965))
fig.savefig("figs/hindcast_validation/anomcorr_by_start_month.png",dpi=300)
print("Saved figs/hindcast_validation/anomcorr_by_start_month.png")
plt.close(fig)

scol={"All":"k","El Nino":"#eb6834","non-El Nino":"#1baf7a"}
slab={"All":"All months","El Nino":"El Niño","non-El Nino":"Non-El Niño"}
fig,axs=month_grid()
for i,ax in enumerate(axs.ravel()):
	for k in ["All","El Nino","non-El Nino"]:
		f=R[(R.source=="fc")&(R.stratum==k)&(R.start_month==i+1)].sort_values("lead_month")
		c=R[(R.source=="clim")&(R.stratum==k)&(R.start_month==i+1)].sort_values("lead_month")
		ax.fill_between(f.lead_month,f.auc_lo,f.auc_hi,color=scol[k],alpha=0.1,lw=0)
		ax.plot(f.lead_month,f.auc,color=scol[k],lw=1.2,marker="o",ms=1.8,label=slab[k])
		#Climatology differs by lead here because each lead targets a different calendar month
		ax.plot(c.lead_month,c.auc,color=scol[k],lw=0.8,ls="--")
	ax.set_ylim(0.75,1.0)
ax.plot([],[],color="0.4",lw=0.8,ls="--",label="Climatology")
for ax in axs[:,0]:
	ax.set_ylabel("ROC area (DHW ≥ 4)")
h,l=axs[-1,-1].get_legend_handles_labels()
fig.legend(h,l,loc="upper center",ncol=4,frameon=False,fontsize=7)
fig.tight_layout(rect=(0,0,1,0.965))
fig.savefig("figs/hindcast_validation/dhw_roc_by_start_month.png",dpi=300)
print("Saved figs/hindcast_validation/dhw_roc_by_start_month.png")
