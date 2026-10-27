import subprocess
import pandas as pd

#Table (LaTeX -> PDF -> JPG, as tables/regional_exposure_table) of the bleaching surveys used to validate the bleaching
#forecasts (population-level surveys with forecast DHW at all leads; the sample of 31): per region, all surveys and
#those with >= 10% bleaching, outside El Nino windows and in each El Nino window (ONI events extended by 6 months, by
#survey month). Run locally after 36_bleaching_data_availability.py.

T=pd.read_csv("tables/bleaching_survey_availability.csv")
E=pd.read_csv("tables/bleaching_survey_availability_events.csv").set_index("region")
events=["1997/98","2009/10","2015/16","2023/24"]
order=["Caribbean","East_Africa","Coral_Triangle_S","Coral_Triangle_NE","GBR","SW_Pacific","Eastern_Indo_Pacific","Red_Sea","Other"]
lab={"Caribbean":"Caribbean","East_Africa":"East Africa","Coral_Triangle_S":"Southern Coral Triangle",
	"Coral_Triangle_NE":"Northern \\& Eastern Coral Triangle","GBR":"Great Barrier Reef","SW_Pacific":"SW Pacific",
	"Eastern_Indo_Pacific":"Eastern Indo-Pacific","Red_Sea":"Red Sea","Other":"Other reefs","All":"All regions"}

def parse(v):
	"""'n (b)' -> (n, b)."""
	n,b=str(v).replace(")","").split(" (")
	return int(n),int(b)

def cell(n,b):
	return format(n,",") + " (" + format(b,",") + ")"

rows=[]
tot={e:[0,0] for e in events}
for r in order+["All"]:
	t=T[T.region==r].set_index("period")
	n_all=int(t.surveys.sum())
	b_all=int(t.bleached_10pct.sum())
	non=t.loc["non-El Nino"]
	cells=[cell(n_all,b_all),cell(int(non.surveys),int(non.bleached_10pct))]
	for e in events:
		if r=="All":
			n,b=tot[e]
		else:
			n,b=parse(E.loc[r,e]) if r in E.index else (0,0)
			tot[e][0]+=n
			tot[e][1]+=b
		cells.append(cell(n,b))
	rows.append(lab[r] + " & " + " & ".join(cells) + " \\\\")

tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{19.5cm}
\captionof{table}{Bleaching surveys used to validate the bleaching forecasts, by region: number of population-level surveys
with forecast DHW at all lead months, with the number recording $\geq$ 10\% bleaching in brackets. El Ni\~no columns are
surveys within each El Ni\~no window (ONI event extended by 6 months, by survey month: November 1996--November 1998,
January 2009--October 2010, May 2014--November 2016, November 2022--October 2024).}
\centering
\small
\begin{tabular}{lcccccc}
\hline
 & & & \multicolumn{4}{c}{El Ni\~no} \\
\cline{4-7}
Region & All surveys & Non-El Ni\~no & 1997/98 & 2009/10 & 2015/16 & 2023/24 \\
\hline
""" + "\n".join(rows[:-1]) + r"""
\hline
""" + rows[-1] + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
open("tables/bleaching_survey_table.tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/bleaching_survey_table.tex"],check=True,
	stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/bleaching_survey_table.pdf","tables/bleaching_survey_table"],check=True)
for ext in ["aux","log"]:
	subprocess.run(["rm","-f","tables/bleaching_survey_table." + ext])
print("Saved tables/bleaching_survey_table.{tex,pdf,jpg}")
