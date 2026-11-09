import os
import subprocess
import numpy as np
import pandas as pd

#GBR observations at each step of adding data to the Coracle baseline (as 06/11): (i) Coracle baseline (extravars file,
#Population level incl. singleton sites), (ii) + GBR transects and RHIS, (iii) + GBR aerial surveys. GBR = Coracle
#ecoregions containing "Great Barrier Reef" (the GBR regional model). Observations, sites, years, DHW median and range,
#and observations >= 10% bleached; cumulative rows plus the rows added at each step.
#Output: tables/table_gbr_steps.{tex,pdf,jpg}. Run from inside bleaching_additions/exploratory/gbr/ after 04/05.

os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.makedirs("tables",exist_ok=True)
C=pd.read_csv("/home/mkotz/Documents/projects/Coracle/bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv",low_memory=False)
S=pd.read_csv("../../data/gbr/coracle_additions_surveys.csv").merge(pd.read_csv("../../data/gbr/coracle_additions_dhw.csv")[["source_id","dhw"]],on="source_id")
S=S.rename(columns={"dhw":"DHW"})
cols=["Site_ID","Date_Year","Percent_Bleached","DHW","Ecoregion_Name"]
gbr=lambda d:d[d.Ecoregion_Name.astype(str).str.contains("Great Barrier Reef")]
base=gbr(C[cols])
tr=gbr(S[S.survey_type.isin(["transect","rhis"])][cols])
ae=gbr(S[S.survey_type=="aerial"][cols])

def years(y):
	y=sorted(set(int(v) for v in y.dropna()))
	parts,start,prev=[],y[0],y[0]
	for v in y[1:]+[None]:
		if v is not None and v==prev+1:
			prev=v
			continue
		parts.append(str(start) if start==prev else str(start) + "--" + str(prev))
		if v is not None:
			start=prev=v
	return ", ".join(parts)
def row(lab,d,bold=False):
	"""Repeat sites: >= 2 observations with DHW in d."""
	h=d.DHW.dropna()
	r=d.dropna(subset=["DHW"]).Site_ID.value_counts()
	rep=d.Site_ID.isin(r[r>=2].index)&d.DHW.notna()
	cells=[lab,format(len(d),","),format(int(rep.sum()),","),format(int(len(d)-rep.sum()),","),format(d.Site_ID.nunique(),","),
		format(d.Site_ID[rep].nunique(),","),format(d.Site_ID.nunique()-d.Site_ID[rep].nunique(),","),years(d.Date_Year),format(np.median(h),".1f"),
		format(h.min(),".1f") + "--" + format(h.max(),".1f"),format(int((h>=4).sum()),","),format(int((d.Percent_Bleached>=10).sum()),",")]
	if bold:
		cells=["\\textbf{" + c + "}" for c in cells]
	return " & ".join(cells) + " \\\\"
body=[row("(i) Coracle baseline",base,True),
	row("\\quad added: transects (in-water)",gbr(S[S.survey_type=="transect"][cols])),
	row("\\quad added: RHIS (visual in-water)",gbr(S[S.survey_type=="rhis"][cols])),
	row("(ii) Coracle + transects + RHIS",pd.concat([base,tr]),True),
	row("\\quad added: aerial surveys",ae),
	row("(iii) Coracle + transects + RHIS + aerial",pd.concat([base,tr,ae]),True)]
caption=("Great Barrier Reef bleaching observations at each step of adding data to the Coracle baseline (Population-level "
	"surveys including single-survey sites; Coracle ecoregions of the Great Barrier Reef, as the regional impact model). "
	"New data: one observation per site and month at sites with $\\geq$ 2 site-months (transect and RHIS sites: 0.5 km "
	"clusters by programme and depth band; aerial: reefs by GBRMPA reef ID, categories converted to \\% with the "
	"mid-points of Eakin et al. 2026, 2020 classes 4 and 5 both $>$60\\%). DHW: observed CoralTemp monthly maximum in the "
	"survey month. Repeat / single: observations and sites at sites with $\\geq$ 2 / fewer than 2 observations with DHW in "
	"that row's data; single-observation sites are absorbed by the site fixed effect and do not inform the impact model.")
header=("Data & \\multicolumn{3}{c}{Observations} & \\multicolumn{3}{c}{Sites} & Years & DHW & DHW range & DHW & $\\geq$ 10\\% \\\\\n"
	" & all & repeat & single & all & repeat & single & & median & & $\\geq$ 4 & bleached \\\\")
tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{24cm}
\setcounter{table}{2}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{p{5.4cm}rrrrrrlrlrr}
\hline
""" + header + r"""
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
open("tables/table_gbr_steps.tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/table_gbr_steps.tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/table_gbr_steps.pdf","tables/table_gbr_steps"],check=True)
for ext in ["aux","log"]:
	os.remove("tables/table_gbr_steps." + ext)
print("Saved tables/table_gbr_steps.{tex,pdf,jpg}")
