import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
apply_figstyle()
from matplotlib.lines import Line2D
import os

#Skill of the forecast DHW (24_skill_metrics.py output, copied to data/skill/), run locally:
# skill_global: global skill vs lead time, El Nino vs non-El Nino target months (DHW >= 4 solid,
#   >= 8 dashed, persistence grey, 95% year-bootstrap ranges for DHW >= 4)
# skill_regions: Brier skill score vs climatology per region, El Nino vs non-El Nino
# skill_events: hit rate, false alarm ratio and frequency bias per El Nino event; 25 vs 51 members 2023/24

S=pd.read_csv("data/skill/skill_cells.csv")
R=pd.read_csv("data/skill/skill_regional_pct.csv")
os.makedirs("figs/hindcast_validation",exist_ok=True)
col={"El Nino":"#eb6834","non El Nino":"#1baf7a"}
lab={"El Nino":"El Niño","non El Nino":"Non-El Niño"}
ls={4:"-",8:"--"}
leads=np.arange(1,8)

def style(ax,ylabel,ylim=None,zero=False):
	ax.set_xticks(leads)
	ax.set_xlabel("Lead month")
	ax.set_ylabel(ylabel)
	if ylim is not None:
		ax.set_ylim(*ylim)
	if zero:
		ax.axhline(0,color="0.6",lw=0.6)
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)

def letter(ax,i,x=-0.02,y=1.04,ha="right"):
	#a-z, then aa, ab, ...
	az="abcdefghijklmnopqrstuvwxyz"
	lab=az[i] if i<26 else az[i//26-1]+az[i%26]
	ax.text(x,y,lab,transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha=ha,va="bottom")

#### Global skill vs lead ####
G=S[(S.level=="region")&(S.unit=="Global")&(S.ens=="m25")]
panels=[("hit_rate","Hit rate","pers_hit_rate",(0,1),False),
	("false_alarm_ratio","False alarm ratio","pers_false_alarm_ratio",(0,1),False),
	("bss_clim","Brier skill score vs climatology",None,(-0.2,1),True),
	("bss_pers","Brier skill score vs persistence",None,(-0.2,1),True),
	("dhw_corr","DHW correlation (cells)","pers_dhw_corr",(0,1),False)]
fig,axs=plt.subplots(2,3,figsize=(WIDTH,4.6))
axs=axs.ravel()
for i,(m,ylabel,pm,ylim,zero) in enumerate(panels):
	ax=axs[i]
	for st in ["non El Nino","El Nino"]:
		for t in [4,8]:
			d=G[(G.stratum==st)&(G.threshold==t)].sort_values("lead_month")
			ax.plot(d.lead_month,d[m],color=col[st],ls=ls[t],lw=1.5,marker="o",ms=2.5)
			if t==4 and m + "_lo" in d:
				ax.fill_between(d.lead_month,d[m + "_lo"],d[m + "_hi"],color=col[st],alpha=0.15,lw=0)
			if pm is not None and t==4:
				ax.plot(d.lead_month,d[pm],color="0.55",ls=":" if st=="El Nino" else "-.",lw=1)
	style(ax,ylabel,ylim,zero)
	letter(ax,i)
#Regional % exceeding: anomaly correlation
ax=axs[5]
g=R[R.region=="Global"]
for st in ["non El Nino","El Nino"]:
	for t in [4,8]:
		d=g[(g.stratum==st)&(g.threshold==t)].sort_values("lead_month")
		ax.plot(d.lead_month,d.anom_corr,color=col[st],ls=ls[t],lw=1.5,marker="o",ms=2.5)
		if t==4:
			ax.plot(d.lead_month,d.pers_anom_corr,color="0.55",ls=":" if st=="El Nino" else "-.",lw=1)
style(ax,"Anomaly correlation (% of cells)",(-0.2,1),True)
letter(ax,5)
handles=[Line2D([],[],color=col["El Nino"],lw=1.5,label="El Niño target months"),
	Line2D([],[],color=col["non El Nino"],lw=1.5,label="Non-El Niño target months"),
	Line2D([],[],color="0.3",ls="-",lw=1.5,label="DHW ≥ 4"),Line2D([],[],color="0.3",ls="--",lw=1.5,label="DHW ≥ 8"),
	Line2D([],[],color="0.55",ls=":",lw=1,label="Persistence (El Niño)"),
	Line2D([],[],color="0.55",ls="-.",lw=1,label="Persistence (non-El Niño)")]
fig.legend(handles=handles,loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(0.5,0))
fig.tight_layout(rect=(0,0.09,1,1))
fig.savefig("figs/hindcast_validation/skill_global.png",dpi=300)
plt.close(fig)

#### Brier skill score vs climatology per region ####
regions=["Global","Caribbean","East_Africa","Coral_Triangle_S","Coral_Triangle_NE","GBR","SW_Pacific","Red_Sea"]
labels={"Global":"Global","Caribbean":"Caribbean","East_Africa":"East Africa","Coral_Triangle_S":"Southern Coral Triangle",
	"Coral_Triangle_NE":"N. & E. Coral Triangle","GBR":"Great Barrier Reef","SW_Pacific":"SW Pacific","Red_Sea":"Red Sea"}
Rg=S[(S.level=="region")&(S.ens=="m25")]
fig,axs=plt.subplots(2,4,figsize=(WIDTH,3.8),sharex=True,sharey=True)
for i,(ax,reg) in enumerate(zip(axs.ravel(),regions)):
	for st in ["non El Nino","El Nino"]:
		for t in [4,8]:
			d=Rg[(Rg.unit==reg)&(Rg.stratum==st)&(Rg.threshold==t)].sort_values("lead_month")
			ax.plot(d.lead_month,d.bss_clim,color=col[st],ls=ls[t],lw=1.3,marker="o",ms=2)
			if t==4:
				ax.fill_between(d.lead_month,d.bss_clim_lo,d.bss_clim_hi,color=col[st],alpha=0.15,lw=0)
	ax.text(0.04,0.06,labels[reg],transform=ax.transAxes)
	style(ax,"Brier skill score" if i%4==0 else "",(-0.3,1),True)
	if i<4:
		ax.set_xlabel("")
	letter(ax,i)
fig.legend(handles=handles[:4],loc="lower center",ncol=4,frameon=False,bbox_to_anchor=(0.5,0))
fig.tight_layout(rect=(0,0.06,1,1))
fig.savefig("figs/hindcast_validation/skill_regions.png",dpi=300)
plt.close(fig)

#### Per El Nino event and region ####
#Rows: Global and regions; columns: anomaly correlation of the regional % of cells >= DHW 4 across
#initializations in the event window, then cell-level hit rate, false alarm ratio, frequency bias and
#Brier skill score vs climatology (DHW >= 4)
events=["El Nino 1997/98","El Nino 2009/10","El Nino 2015/16","El Nino 2023/24"]
ecol=dict(zip(events,["#2a78d6","#1baf7a","#eb6834","#e87ba4"]))
ev_regions=["Global","Caribbean","East_Africa","Coral_Triangle_S","Coral_Triangle_NE","GBR","SW_Pacific"]
E=S[(S.level=="region")&(S.ens=="m25")&(S.threshold==4)]
RA=R[R.threshold==4]
cols=[("anom_corr","Anomaly\ncorrelation",(-1,1),RA),("hit_rate","Hit rate",(0,1),E),
	("false_alarm_ratio","False alarm\nratio",(0,1),E),("freq_bias","Frequency\nbias",(0,4),E),
	("bss_clim","Brier skill\nscore",(-1.7,1),E)]
fig,axs=plt.subplots(len(ev_regions),len(cols),figsize=(WIDTH,8.8),sharex=True)
#No panel letters (35 panels): panels are identified by row (region) and column (metric)
for i,reg in enumerate(ev_regions):
	for j,(m,ylabel,ylim,src) in enumerate(cols):
		ax=axs[i,j]
		ucol="unit" if "unit" in src else "region"
		#Non-El Nino target months as reference, beneath the events
		d=src[(src[ucol]==reg)&(src.stratum=="non El Nino")].sort_values("lead_month")
		ax.plot(d.lead_month,d[m],color="0.6",lw=1.6,label="Non-El Niño",zorder=1)
		for ev in events:
			d=src[(src[ucol]==reg)&(src.stratum==ev)].sort_values("lead_month")
			ax.plot(d.lead_month,d[m],color=ecol[ev],lw=1.3,marker="o",ms=2,label=ev.replace("El Nino ",""))
		if m=="freq_bias":
			ax.axhline(1,color="0.6",lw=0.6)
		if m in ["anom_corr","bss_clim"]:
			ax.axhline(0,color="0.6",lw=0.6)
		style(ax,"",ylim)
		if i<len(ev_regions)-1:
			ax.set_xlabel("")
		if m in ["hit_rate","false_alarm_ratio"]:
			ax.set_yticks([0,0.5,1])
		if i==0:
			ax.set_title(ylabel,pad=8)
	axs[i,0].set_ylabel(labels[reg].replace("N. & E. ","N. & E.\n").replace("Southern ","Southern\n").replace("Great Barrier Reef","Great Barrier\nReef"))
h,l=axs[0,0].get_legend_handles_labels()
fig.legend(h[1:]+h[:1],l[1:]+l[:1],loc="lower center",ncol=5,frameon=False,bbox_to_anchor=(0.5,0))
fig.tight_layout(rect=(0,0.03,1,1))
fig.savefig("figs/hindcast_validation/skill_events.png",dpi=300)
plt.close(fig)

#### Ensemble size, 2023/24 window ####
W=S[(S.level=="region")&(S.unit=="Global")&(S.stratum=="2023/24 window")&(S.threshold==4)]
fig,ax=plt.subplots(figsize=(WIDTH/3,2.2))
for ens,c,l in [("m25","0.4","25 members"),("m51","k","51 members")]:
	d=W[W.ens==ens].sort_values("lead_month")
	ax.plot(d.lead_month,d.bss_clim,color=c,lw=1.5,marker="o",ms=2.5,label=l,ls="-" if ens=="m51" else "--")
style(ax,"Brier skill score",(0,1))
ax.legend(frameon=False,loc="upper right")
fig.tight_layout()
fig.savefig("figs/hindcast_validation/skill_ensemble_size.png",dpi=300)
plt.close(fig)
print("Saved figs/hindcast_validation/skill_global.png, figs/hindcast_validation/skill_regions.png, figs/hindcast_validation/skill_events.png, figs/hindcast_validation/skill_ensemble_size.png")
