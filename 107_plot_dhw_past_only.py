import sys
import pandas as pd
from pastonly_plot import row_figure,latex_table,fmt

#Past-only ("no future data") DHW skill figure and table (user 2026-11-18; counterpart of 106 for bleaching, layout of 102 after),
#from 104. Default = rolling design (user 2026-11-18, MAIN): every test year Y forecast with fit_2002-(Y-1) and k / climatology from
#years < Y, first row = all test years pooled (contingency tables summed), then one row per year. Argument "frozen": one row per start
#year Y0 (fit_2002-(Y0-1) for every forecast, test on all cell-months from Y0 to 2026-04, expanding windows). Columns ROC / SEDI / H /
#F / false alarm ratio / frequency bias of DHW >= 4 (t8: >= 8) by lead, pooled over the five forecast coral reef provinces, past-only
#(red) vs the main product with leave-one-year-out k (black); dashed = each system's climatology (past-only / LOYO) with its own k.
#Usage: python 107_plot_dhw_past_only.py [t8] [frozen] [rows=2017,2019,...]
#Input: data/skill/expanding/dhw_past_only[_t8].csv (104, from the HPC). Outputs: figs/hindcast_validation/v2_mixed/
#past_only_<rolling|expanding>_dhw[_t8].png, tables/past_only_<rolling|expanding>_dhw[_t8].{tex,pdf,jpg}

TSX="_t8" if "t8" in sys.argv[1:] else ""
THR=8 if TSX else 4
FROZEN="frozen" in sys.argv[1:]
DES="frozen" if FROZEN else "rolling"
NAME="expanding" if FROZEN else "rolling"
R=pd.read_csv("data/skill/expanding/dhw_past_only" + TSX + ".csv",dtype={"start_year":str})
if "design" not in R:
	R["design"]="frozen"
R=R[(R.group=="Global")&(R.design==DES)].rename(columns={"start_year":"row","system":"variant"})
years=sorted(r for r in R.row.unique() if r!="All")
ROWS=years if FROZEN else ["All"]+years
a=next((x for x in sys.argv[1:] if x.startswith("rows=")),None)
if a:
	ROWS=[y for y in ROWS if y=="All" or y in a[5:].split(",")]
END="2026-04"
VAR=[("Past-only","Past-only clim","#d62828","Past-only (DHW bias adjustment, k " + ("from earlier years)" if FROZEN else "up to the year before)")),
	("Past-only (50%)",None,"#f4a261","Past-only, 50% rule (≥ 13 of 25 members)"),
	("Main (LOYO)","Main clim (LOYO)","0.15","Main (bias adj. 2002–2025, LOYO k)")]
def b_of(c,l=1):
	return R[(R.row==c)&(R.variant=="Past-only")&(R.lead==l)].iloc[0]
def label(c):
	b=b_of(c)
	test="Test: " + format(round(b.n/1e6,1)) + "M\n  (" + format(round(b.n_events/1e3),",") + "k events)"
	if c=="All":
		return (years[0] + "–" + years[-1],"All test years\n" + test)
	if FROZEN:
		return (c + "–" + END[:4],"Train: " + format(int(b.train_n/1e6),",") + "M\n  (" + format(round(b.train_events/1e3),",")
			+ "k events)\n" + test)
	return (c,"Train: " + format(int(b.train_n/1e6),",") + "M\n  (" + format(round(b.train_events/1e3),",") + "k events)\n" + test)
row_figure(R,ROWS,VAR,list(range(1,8)),label,"figs/hindcast_validation/v2_mixed/past_only_" + NAME + "_dhw" + TSX + ".png")
body=[]
for c in ROWS:
	d0=R[R.row==c]
	b=b_of(c)
	cells=[]
	for v,vc in [("Past-only","Past-only clim"),("Main (LOYO)","Main clim (LOYO)")]:
		d=d0[d0.variant==v].set_index("lead")
		cl=d0[d0.variant==vc].set_index("lead")
		cells+=[fmt(d.sedi.get(l)) for l in [1,4,7]]+[fmt(cl.sedi.get(1))]+[fmt(d.freq_bias.get(l)) for l in [1,4,7]]
	if c=="All":
		head=[years[0] + "--" + years[-1],"rolling","",""]
	else:
		head=[c + ("--" + END[:4] if FROZEN else ""),"2002--" + str(int(c)-1),format(b.train_n/1e6,".1f"),format(b.train_events/1e3,".0f")]
	body.append(" & ".join(head+[format(b.n/1e6,".2f"),format(b.n_events/1e3,".0f")]+cells) + " \\\\")
	if c=="All":
		body.append("\\hline")
rule=b.test_rule
if FROZEN:
	design=("for each start year, the forecast DHW of the expanding-window bias adjustment fitted on CoralTemp 2002 to the year before "
		"(members 0--24), the member-fraction threshold k tuned per coral reef province and lead to frequency bias 1 on the reforecasts of "
		"earlier target years (from 1985) and a climatology of earlier years only, scored on all cell-months from the start year to " + END
		+ " (expanding windows: rows overlap; five forecast provinces pooled"
		+ ("; at lead $l$ only forecasts initialised from January of the start year" if rule=="init" else "") + ")")
else:
	design=("rolling design: every year is forecast with the DHW of the expanding-window bias adjustment fitted on CoralTemp 2002 to the "
		"year before (members 0--24), the member-fraction threshold k tuned per coral reef province and lead to frequency bias 1 on that "
		"fit's reforecasts of earlier target years (from 1985) and a climatology of earlier years only; scored on that year's cell-months "
		"(five forecast provinces pooled) and pooled over all test years (first row; contingency tables summed)")
caption=("``No future data'' DHW $\\geq$ " + str(THR) + " skill, " + design + ", against the main product (bias adjustment 2002--2025) "
	"with leave-one-year-out k on the same cell-months. SEDI at leads 1, 4 and 7 and of each system's climatology (lead-1 sample), "
	"frequency bias at leads 1, 4 and 7. Training and test sizes in millions of cell-months and thousands of events (test: lead 1).")
latex_table("tables/past_only_" + NAME + "_dhw" + TSX,caption,"llrrrr" + "r"*14,
	r""" & & \multicolumn{2}{c}{Training} & \multicolumn{2}{c}{Test} & \multicolumn{7}{c}{Past-only} & \multicolumn{7}{c}{Main (LOYO k)} \\
 & & & & & & \multicolumn{4}{c}{SEDI} & \multicolumn{3}{c}{Bias} & \multicolumn{4}{c}{SEDI} & \multicolumn{3}{c}{Bias} \\
""" + ("Start" if FROZEN else "Year") + r""" & DHW fit & M & k ev. & M & k ev. & L1 & L4 & L7 & Clim. & L1 & L4 & L7 & L1 & L4 & L7 & Clim. & L1 & L4 & L7 \\""",body)
