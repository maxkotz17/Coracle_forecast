import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

#Plan Stage 1c figure: in-water % bleached (x; mean of the in-water surveys paired with each aerial score, 15) vs the
#aerial score (y; Eakin et al. 2026 category mid-point, small vertical jitter; shaded bands = category ranges), with the
#1:1 line. Rows: in-water surveys on the same reef (outline + 1 km) / within 5 km; columns: all in-water surveys / only
#those <= 6 m / only those > 6 m deep (aerial observers score the shallow reef flat and crest). Colour: in-water source(s); marker:
#year; size: number of in-water surveys averaged. A point inside its band where the 1:1 line crosses = in-water value
#within the aerial category range.
#Output: figs/aerial_vs_inwater_scatter.png. Run from inside bleaching_additions/exploratory/gbr/ after 15.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,"../../..")
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()
MID={0:0.0,1:5.5,2:20.5,3:45.5,4:80.5}
RANGE={0:(0,1),1:(1,10),2:(10,30),3:(30,60),4:(60,100)}
M=pd.read_csv("data/aerial_inwater_pairs.csv")
M["src"]=np.where(M.refs.str.contains(";"),"Mixed",M.refs)
cols={"RHIS":"#2a78d6","Transect":"#eda100","Coracle (GCBD)":"#c0392b","Mixed":"0.45"}
marks={2016:"o",2017:"s"}
rng=np.random.default_rng(1)

fig,axs=plt.subplots(2,3,figsize=(WIDTH,4.6),sharex=True,sharey=True)
combos=[(how,dep) for how in ["same reef","within 5 km"] for dep in ["all","<= 6 m","> 6 m"]]
for ax,(how,dep) in zip(axs.ravel(),combos):
	m=M[(M.match==how)&(M.depth==dep)]
	for c,(lo,hi) in RANGE.items():
		ax.axhspan(lo,hi,color="0.93" if c%2==0 else "0.86",lw=0,zorder=0)
	ax.plot([0,100],[0,100],color="k",lw=0.8,ls="--",zorder=1)
	y=m.pct+rng.uniform(-1.5,1.5,len(m))
	for (s,yr),d in m.groupby(["src","year"]):
		ax.scatter(d.inwater,y[d.index],s=6+3*np.minimum(d.n_w,10),marker=marks[yr],facecolor=cols[s],edgecolor="white",lw=0.3,alpha=0.85,zorder=2)
	ax.set_xlim(-2,102)
	ax.set_ylim(-3,102)
	ax.set_aspect("equal")
	if ax in axs[1]:
		ax.set_xlabel("In-water bleaching (%)")
	ax.spines[["top","right"]].set_visible(False)
for ax in axs[:,0]:
	ax.set_ylabel("Aerial bleaching score (%)")
axs[0,0].set_yticks([0,10,30,60,100])
for i,ax in enumerate(axs.ravel()):
	ax.text(-0.02,1.03,"abcdef"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
h=[Line2D([],[],ls="",marker="o",mfc=cols[s],mec="white",ms=5) for s in cols]+[Line2D([],[],ls="",marker=marks[y],mfc="0.6",mec="white",ms=5) for y in marks]
fig.legend(h,list(cols)+[str(y) for y in marks],loc="upper center",ncol=6,frameon=False)
fig.tight_layout(rect=(0,0,1,0.95))
os.makedirs("figs",exist_ok=True)
fig.savefig("figs/aerial_vs_inwater_scatter.png",dpi=300)
print("Saved figs/aerial_vs_inwater_scatter.png")
for (dep,how),m in M.groupby(["depth","match"]):
	lo=m["cat"].map(lambda c:RANGE[c][0]);hi=m["cat"].map(lambda c:RANGE[c][1])
	print(dep,how,"in-water within aerial range",round(100*((m.inwater>=lo)&(m.inwater<=hi)).mean()),"%; below",round(100*(m.inwater<lo).mean()),
		"%; above",round(100*(m.inwater>hi).mean()),"%")
