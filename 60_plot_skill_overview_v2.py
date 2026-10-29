import sys
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.collections import LineCollection
from coracle_utils import hindcast_only
from skillplots import leads,regions,rlab,rcol
apply_figstyle()

#Main "forecast system skill" figure, new baseline (PLAN_aerial_baseline.md, Stage 3; replaces 33 for the paper).
fig=plt.figure(figsize=(WIDTH,7.6))
gs=gridspec.GridSpec(3,3,figure=fig,height_ratios=[1.05,1,1],hspace=0.48,wspace=0.32,left=0.07,right=0.93,top=0.97,bottom=0.07)
axa=fig.add_subplot(gs[0,:])
axb,axc,axd=[fig.add_subplot(gs[1,k]) for k in range(3)]
axe,axf,axg=[fig.add_subplot(gs[2,k]) for k in range(3)]

#### a: time series (as 33) ####
t0,t1=pd.Timestamp("2005-01-01"),pd.Timestamp("2025-12-01")
cmap=plt.get_cmap("viridis_r",7)
segs,cols=[],[]
for init,d in G[(G.init>=t0)&(G.target<=t1)].groupby("init"):
	d=d.sort_values("lead_month")
	x=matplotlib.dates.date2num(d.target)
	y=d.fc_pct.values
	for k in range(len(x)-1):
		segs.append([(x[k],y[k]),(x[k+1],y[k+1])])
		cols.append(cmap(d.lead_month.values[k+1]-1))
axa.add_collection(LineCollection(segs,colors=cols,linewidths=0.6,alpha=0.8))
O=G[(G.target>=t0)&(G.target<=t1)].drop_duplicates("target").sort_values("target")
axa.plot(O.target,O.obs_pct,color="k",lw=1.4,zorder=3,label="Observed (CoralTemp)")
axa.set_xlim(t0,t1)
axa.set_ylim(0,None)
axa.set_ylabel("Reef cells with DHW ≥ 4 (%)")
axa.legend(frameon=False,loc="upper left")
sm=plt.cm.ScalarMappable(cmap=cmap,norm=matplotlib.colors.BoundaryNorm(np.arange(0.5,8.5),7))
cb=fig.colorbar(sm,ax=axa,fraction=0.02,pad=0.01,ticks=leads,aspect=15)
cb.set_label("Forecast lead month")

#### b: anomaly correlation ####
for k in ["Global"]+regions:
	d=A[A.region==k].sort_values("lead_month")
	sig=np.array([bool(AS.significant.get((k,l),False)) for l in d.lead_month])
	line(axb,d.lead_month,d.anom_corr,sig,"k" if k=="Global" else rcol[k],"Global" if k=="Global" else rlab[k],
		lw=1.8 if k=="Global" else 1.1,zorder=3 if k=="Global" else 2)
axb.set_xticks(leads)
axb.set_xlabel("Forecast lead month")
axb.set_ylabel("Anomaly correlation (% cells DHW ≥ 4)")
axb.set_ylim(0.25,1.02)
axb.legend(frameon=False,loc="lower left",ncol=2,fontsize=5.5,columnspacing=0.6,handlelength=1.2)

#### c, d: DHW SEDI and ROC ####
scol={"All":"k","El Nino":"#eb6834","non-El Nino":"#1baf7a"}
slab={"All":"All","El Nino":"El Niño","non-El Nino":"Non-El Niño"}
for ax,m,yl in [(axc,"sedi","SEDI (DHW ≥ 4)"),(axd,"roc","ROC area (DHW ≥ 4)")]:
	for k in scol:
		d=DS[(DS.stratum==k)&(DS.metric==m)].sort_values("lead")
		sig=d.significant.values&((d.value>0).values if m=="sedi" else True)
		line(ax,d.lead,d.value,sig,scol[k],slab[k])
		if m=="roc":
			c=Rd[(Rd.source=="clim")&(Rd.stratum==k)&(Rd.lead_month==1)]
			if len(c):
				ax.axhline(c.auc.iloc[0],color=scol[k],ls="--",lw=0.7)
	ax.set_xticks(leads)
	ax.set_xlabel("Forecast lead month")
	ax.set_ylabel(yl)
axc.legend(frameon=False,loc="lower left",fontsize=6)

#### e-g: bleaching ####
X=np.arange(0,8)
def xaxis(ax,yl):
	ax.set_xticks(X)
	ax.set_xticklabels(["Obs."]+[str(l) for l in leads])
	ax.set_xlabel("Forecast lead month")
	ax.set_ylabel(yl)
for k in scol:
	d=AS_[(AS_.stratum==k)&(AS_.metric=="sedi")].set_index("lead").value.reindex(X)
	sig=np.array([bool(SH.significant.get((k,l,"sedi_P2"),False)) and d.get(l,np.nan)>0 for l in X])
	line(axe,X,d.values,sig,scol[k],slab[k])
xaxis(axe,"SEDI (bleaching ≥ 10%)")
axe.legend(frameon=False,loc="lower left",fontsize=6)
breg={"GBR":("Great Barrier Reef","#e87ba4"),"Caribbean":("Caribbean","#2a78d6"),"Coral_Triangle":("Coral Triangle","#eb6834"),
	"Other regions":("Other regions","0.45")}
for k,(lab,c) in breg.items():
	d=AR[(AR.group==k)&(AR.metric=="sedi")].set_index("lead").value.reindex(X)
	sig=np.array([bool(SH.significant.get((k,l,"sedi_P2"),False)) and d.get(l,np.nan)>0 for l in X])
	line(axf,X,d.values,sig,c,lab)
	d=Q[(Q.stratum==k)&(Q.metric=="roc")].set_index("lead")
	sig=np.array([bool(SH.significant.get((k,l,"roc"),False)) for l in X])
	line(axg,X,d.value.reindex(X).values,sig,c,lab)
	axg.axhline(d.value.get(-1,np.nan),color=c,ls="--",lw=0.7)
xaxis(axf,"SEDI (bleaching ≥ 10%)")
xaxis(axg,"ROC area (bleaching ≥ 10%)")
for ax in [axc,axe,axf]:
	ax.axhline(0,color="0.6",lw=0.5)
axf.legend(frameon=False,loc="lower left",ncol=2,fontsize=6)
for ax in [axc,axe,axf]:
	ax.set_ylim(-0.1,1.0)

for ax in [axa,axb,axc,axd,axe,axf,axg]:
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
for i,ax in enumerate([axa,axb,axc,axd,axe,axf,axg]):
	ax.text(-0.02 if i>0 else -0.01,1.04,"abcdefg"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
import os
os.makedirs("figs/hindcast_validation/" + SPEC,exist_ok=True)
fig.savefig("figs/hindcast_validation/" + SPEC + "/skill_overview.png",dpi=300)
print("Saved figs/hindcast_validation/" + SPEC + "/skill_overview.png")
