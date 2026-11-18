import sys
import pandas as pd
from pastonly_plot import row_figure,latex_table,fmt

#Past-only ("no future data") DHW skill figure and table (user 2026-11-18; counterpart of 106 for bleaching, layout of 102 after):
#one row per start year Y0 (forecasts of the expanding-window bias adjustment fit_2002-(Y0-1), k and climatology from earlier
#years; 104), columns ROC / SEDI / H / F / false alarm ratio / frequency bias of DHW >= 4 (t8: >= 8) by lead, pooled over the five
#forecast coral reef provinces, past-only (red) vs the main product with leave-one-year-out k (black); dashed = each system's
#climatology (past-only / LOYO) with its own k, scored on each lead's test sample.
#Usage: python 107_plot_dhw_past_only.py [t8] [rows=2017,2019,...]
#Input: data/skill/expanding/dhw_past_only[_t8].csv (104, from the HPC). Outputs: figs/hindcast_validation/v2_mixed/past_only_expanding_dhw[_t8].png,
#tables/past_only_expanding_dhw[_t8].{tex,pdf,jpg}

TSX="_t8" if "t8" in sys.argv[1:] else ""
THR=8 if TSX else 4
R=pd.read_csv("data/skill/expanding/dhw_past_only" + TSX + ".csv")
R=R[R.group=="Global"].rename(columns={"start_year":"row","system":"variant"})
ROWS=sorted(R.row.unique())
a=next((x for x in sys.argv[1:] if x.startswith("rows=")),None)
if a:
	ROWS=[y for y in map(int,a[5:].split(",")) if y in ROWS]
END="2026-04"
VAR=[("Past-only","Past-only clim","#d62828","Past-only (DHW bias adjustment and k from earlier years)"),
	("Main (LOYO)","Main clim (LOYO)","0.15","Main product (bias adjustment 2002–2025, leave-one-year-out k)")]
def label(c):
	b=R[(R.row==c)&(R.variant=="Past-only")&(R.lead==1)].iloc[0]
	b7=R[(R.row==c)&(R.variant=="Past-only")&(R.lead==7)].iloc[0]
	return (str(c) + "–" + END[:4],"Train: " + format(int(b.train_n/1e6),",") + "M\n  (" + format(round(b.train_events/1e3),",")
		+ "k events)\nTest L1: " + format(round(b.n/1e6,1)) + "M\n  (" + format(round(b.n_events/1e3),",") + "k events)\nTest L7: "
		+ format(round(b7.n/1e6,1)) + "M")
row_figure(R,ROWS,VAR,list(range(1,8)),label,"figs/hindcast_validation/v2_mixed/past_only_expanding_dhw" + TSX + ".png")
body=[]
for c in ROWS:
	d0=R[R.row==c]
	b=d0[(d0.variant=="Past-only")&(d0.lead==1)].iloc[0]
	cells=[]
	for v,vc in [("Past-only","Past-only clim"),("Main (LOYO)","Main clim (LOYO)")]:
		d=d0[d0.variant==v].set_index("lead")
		cl=d0[d0.variant==vc].set_index("lead")
		cells+=[fmt(d.sedi.get(l)) for l in [1,4,7]]+[fmt(cl.sedi.get(1))]+[fmt(d.freq_bias.get(l)) for l in [1,4,7]]
	body.append(" & ".join([str(c) + "--" + END[:4],"2002--" + str(c-1),format(b.train_n/1e6,".1f"),format(b.train_events/1e3,".0f"),
		format(b.n/1e6,".2f"),format(b.n_events/1e3,".0f")]+cells) + " \\\\")
rule=b.test_rule
caption=("``No future data'' DHW $\\geq$ " + str(THR) + " skill: for each start year, the forecast DHW of the expanding-window bias "
	"adjustment fitted on 2002 to the year before (members 0--24), the member-fraction threshold k tuned per coral reef province and lead "
	"to frequency bias 1 on the reforecasts of earlier target years (from 1985) and a climatology of earlier years only, scored on all "
	"cell-months from the start year to " + END + " (expanding windows: rows overlap; five forecast provinces pooled"
	+ ("; at lead $l$ only forecasts initialised from January of the start year" if rule=="init" else "") + "), against the "
	"main product (bias adjustment 2002--2025) with leave-one-year-out k on the same cell-months. SEDI at leads 1, 4 and 7 and of "
	"each system's climatology (lead-1 sample), frequency bias at leads 1, 4 and 7. Training and test sizes in millions of cell-months "
	"and thousands of events (test: lead 1).")
latex_table("tables/past_only_expanding_dhw" + TSX,caption,"llrrrr" + "r"*14,
	r""" & & \multicolumn{2}{c}{Training} & \multicolumn{2}{c}{Test} & \multicolumn{7}{c}{Past-only} & \multicolumn{7}{c}{Main (LOYO k)} \\
 & & & & & & \multicolumn{4}{c}{SEDI} & \multicolumn{3}{c}{Bias} & \multicolumn{4}{c}{SEDI} & \multicolumn{3}{c}{Bias} \\
Start & DHW fit & M & k ev. & M & k ev. & L1 & L4 & L7 & Clim. & L1 & L4 & L7 & L1 & L4 & L7 & Clim. & L1 & L4 & L7 \\""",body)
