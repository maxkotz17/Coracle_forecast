import importlib
import sys
import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
apply_figstyle()

#SI figures for all non-global regions (the global versions are the main-text figure from 21):
# exceedance_regions_*: per region, % of reef locations whose peak DHW (left) / heat-driven bleaching (right)
#    exceeds each level, forecast vs counterfactual forecast
# FAFR_regions_*: per region, % of exposed locations with a fraction of attributable forecast risk at or above
#    each threshold, DHW >= 4/8 (left) and bleaching >= 10/20% (right; v2 specs: 10/40%); thresholds with < 10 exposed
#    locations are not drawn
#Two regions per row (DHW | bleaching pairs), one panel letter per region.
#Run locally on 20_exceedance_curves.py and 19_pixels_aggregate.py output.
#Usage: python 35_plot_exceedance_FAFR_regions.py <tag_leads, e.g. 2026-10_dGMT2025_coraltemp_leads2-7> [spec]
#spec (v2_mixed / v2_linear): 20/19 outputs with suffix _<spec> -> figs/Nino_forecast/<spec>/

P=importlib.import_module("21_plot_exceedance_FAFR")
P.run_both_rules()
tag=sys.argv[1]
SPEC,SUF,FIGDIR=P.spec_args(sys.argv[2:])
E=pd.read_csv("data/exceedance_curves_pixels_" + tag + SUF + ".csv")
M=pd.read_csv("data/pixel_metrics_" + tag.split("_leads")[0] + SUF + ".csv")

#Coral reef provinces (70); Red Sea & Arabia, SW Pacific & E Indo-Pacific and Tropical Eastern Pacific have no bleaching model
regions=["Caribbean","GBR","NW_Pacific","Coral_Triangle_S","Coral_Triangle_NE","Western_Indian_Ocean","SW_Pacific","Red_Sea",
	"Tropical_Eastern_Pacific"]
rlab={"Caribbean":"Tropical Atlantic","GBR":"Great Barrier Reef","NW_Pacific":"NW Pacific",
	"Coral_Triangle_S":"Southern Coral Triangle","Coral_Triangle_NE":"Northern & Eastern Coral Triangle",
	"Western_Indian_Ocean":"Western Indian Ocean","SW_Pacific":"SW Pacific & E Indo-Pacific","Red_Sea":"Red Sea & Arabia",
	"Tropical_Eastern_Pacific":"Tropical Eastern Pacific"}
nrow=(len(regions)+1)//2

def region_grid(draw,ylabel,xlabels,ylim_top=None,top=0.975):
	"""5 x 4 grid, two regions per row; draw(ax, region, j) fills the DHW (j=0) and bleaching (j=1) panels.
	Panels of a pair share the y axis and sit close together; a narrow spacer column separates the pairs."""
	fig=plt.figure(figsize=(WIDTH,9.0))
	gs=gridspec.GridSpec(nrow,5,figure=fig,width_ratios=[1,1,0.16,1,1],wspace=0.1,hspace=0.45,
		left=0.085,right=0.99,top=top,bottom=0.045)
	axs=np.array([[fig.add_subplot(gs[r,c]) for c in [0,1,3,4]] for r in range(nrow)])
	for r,reg in enumerate(regions):
		row,c0=r//2,2*(r%2)
		for j in range(2):
			ax=axs[row,c0+j]
			draw(ax,reg,j)
			#Headroom above 100% for the FAFR value labels
			ax.set_ylim(0,100 if ylim_top is None else ylim_top)
			ax.set_yticks(range(0,101,20))
			ax.grid(axis="y",color="0.92",lw=0.5)
			ax.spines[["top","right"]].set_visible(False)
			ax.tick_params(labelsize=7)
			if j==0:
				#Drop the end tick so it does not collide with the 0 of the neighbouring panel
				ax.set_xticks([t for t in ax.get_xticks() if t<ax.get_xlim()[1]-1e-9])
			else:
				ax.set_yticklabels([])
		axs[row,c0].text(-0.02,1.06,"abcdefghi"[r],transform=axs[row,c0].transAxes,fontweight="bold",fontsize=LETTER,ha="right")
		axs[row,c0].text(0.0,1.06,rlab[reg],transform=axs[row,c0].transAxes,fontsize=7)
	#Empty slot of the odd last region
	for ax in axs[nrow-1,2:]:
		ax.set_visible(False)
	#x labels on the lowest panel of each column, y label on the left column of each pair
	for c in range(4):
		col=[axs[r,c] for r in range(nrow) if axs[r,c].get_visible()]
		col[-1].set_xlabel(xlabels[c%2],fontsize=7)
	for r in range(nrow):
		axs[r,0].set_ylabel(ylabel,fontsize=7)
	return fig,axs

def draw_exceedance(ax,reg,j):
	P.exceedance_panel(ax,E,reg,P.variables[j][0],lw=1.3)

fig,axs=region_grid(draw_exceedance,"Reef locations\nexceeding level (%)",["Peak DHW (°C-weeks)","Peak bleaching (%)"],top=0.955)
h,l=axs[0,0].get_legend_handles_labels()
fig.legend(h[::-1],l[::-1],fontsize=7,frameon=False,loc="upper center",ncol=2)
fig.savefig(FIGDIR + "exceedance_regions_pixels_" + tag + P.RSX + ".png",dpi=300)
print("Saved " + FIGDIR + "exceedance_regions_pixels_" + tag + P.RSX + ".png")
plt.close(fig)

def draw_fafr(ax,reg,j):
	var,_,thresholds=P.variables[j]
	P.fafr_panel(ax,M,reg,var,thresholds,lw=1.3,fontsize=6)
	ax.legend(fontsize=6,frameon=False,loc="best",handlelength=1.2,borderaxespad=0.2,labelspacing=0.3)
	ax.set_xticks([0,0.5,1])
	ax.xaxis.set_major_formatter(lambda v,pos: format(v,"g"))

fig,axs=region_grid(draw_fafr,"Exposed locations at or\nabove threshold (%)",["FAFR threshold","FAFR threshold"],ylim_top=112)
fig.savefig(FIGDIR + "FAFR_regions_pixels_" + tag + P.RSX + ".png",dpi=300)
print("Saved " + FIGDIR + "FAFR_regions_pixels_" + tag + P.RSX + ".png")
