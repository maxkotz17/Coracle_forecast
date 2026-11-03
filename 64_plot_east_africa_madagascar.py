import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from figstyle import WIDTH,LETTER,apply as apply_figstyle
apply_figstyle()

#EXPLORATORY diagnostic of the East Africa impact model (v2, 53): why the regional slope turns negative once the MERMAID
#Madagascar surveys (Ecoregion_Name "North and north-east Madagascar" / "West Madagascar", ~30 repeat sites around Nosy Be)
#are assigned to East Africa (63). Population surveys, CoralTemp DHW, East Africa = coral reef province of 63.
#a: Madagascar MERMAID sites in 2019 and 2024, lines join the same site; within-year OLS lines (no fixed effects).
#b, c: 2016 and 2024, Madagascar MERMAID vs the rest of East Africa (year fixed effects are shared across the region,
#so these within-year contrasts enter the fixed-effects slope).
#Output: figs/hindcast_validation/east_africa_madagascar_scatter.png

sm=pd.read_csv("data/sites_map.csv").set_index("Site_ID").coord_id
loc=pd.read_csv("data/location_regions.csv").set_index("coord_id").ECOREGION
ir=pd.read_csv("data/impact_regions_2026-10-29.csv").set_index("ECOREGION").impact_region
DF=pd.read_csv("../Coracle/bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv")
DF=DF[DF.Bleaching_Level=="Population"].dropna(subset=["DHW","Percent_Bleached"])
E=DF[DF.Site_ID.map(sm).map(loc).map(ir)=="East_Africa"].copy()
E["mg"]=E.Ecoregion_Name.isin(["North and north-east Madagascar","West Madagascar"])&(E.Source=="Mermaid")

def ols_line(ax,x,y,color):
	b=np.polyfit(x,y,1)
	xx=np.array([x.min(),x.max()])
	ax.plot(xx,np.polyval(b,xx),color=color,lw=1.2)
	return b[0]

fig,axs=plt.subplots(1,3,figsize=(WIDTH,2.5),layout="constrained",sharey=True)
ax=axs[0]
M=E[E.mg]
yc={2019:"#2a6fb0",2024:"#d9822b"}
P=M[M.Date_Year.isin([2019,2024])].groupby(["Site_ID","Date_Year"])[["DHW","Percent_Bleached"]].mean().unstack()
P=P.dropna()
for s,r in P.iterrows():
	ax.plot([r.DHW[2019],r.DHW[2024]],[r.Percent_Bleached[2019],r.Percent_Bleached[2024]],color="0.8",lw=0.5,zorder=1)
for y,c in yc.items():
	g=M[M.Date_Year==y]
	ax.scatter(g.DHW,g.Percent_Bleached,s=12,color=c,edgecolor="white",lw=0.4,zorder=3)
	b=ols_line(ax,g.DHW,g.Percent_Bleached,c)
	ax.plot([],[],color=c,marker="o",ms=4,lw=1.2,label=str(y) + " (n=" + str(len(g)) + ", slope " + format(b,".1f") + ")")
ax.plot([],[],color="0.8",lw=0.5,label="Same site (" + str(len(P)) + ")")
ax.legend(frameon=False,loc="upper left")
ax.set_ylabel("Bleaching (%)")

gc={True:"#7b3294",False:"#5aae61"}
for ax,y in zip(axs[1:],[2016,2024]):
	for mg in [False,True]:
		g=E[(E.Date_Year==y)&(E.mg==mg)]
		ax.scatter(g.DHW,g.Percent_Bleached,s=12,color=gc[mg],edgecolor="white",lw=0.4,
			label=("Madagascar MERMAID" if mg else "Rest of East Africa") + " (n=" + str(len(g)) + ")")
		ax.scatter(g.DHW.mean(),g.Percent_Bleached.mean(),s=60,marker="D",color=gc[mg],edgecolor="k",lw=0.8,zorder=4)
	ax.set_title(str(y))
h,lab=axs[1].get_legend_handles_labels()
fig.legend(h,[x.split(" (")[0] for x in lab],frameon=False,loc="outside lower right",ncol=2)
for ax,y in zip(axs[1:],[2016,2024]):
	n=[(E[(E.Date_Year==y)&(E.mg==mg)]).shape[0] for mg in [False,True]]
	ax.text(0.98,0.97,"n = " + str(n[0]) + " | " + str(n[1]),transform=ax.transAxes,ha="right",va="top")
for ax,l in zip(axs,"abc"):
	ax.set_xlabel("DHW (°C-weeks)")
	ax.set_ylim(-3,103)
	ax.spines[["top","right"]].set_visible(False)
	ax.text(-0.12 if l=="a" else -0.04,1.02,l,transform=ax.transAxes,fontsize=LETTER,fontweight="bold")
out="figs/hindcast_validation/east_africa_madagascar_scatter.png"
fig.savefig(out,dpi=300)
print("Saved " + out)
