import os
import subprocess
import numpy as np
import pandas as pd

#Summary tables (LaTeX -> PDF -> JPG, as ../42_bleaching_survey_table.py) of GBR bleaching observations:
# table_gbr_sources:  Coracle baseline and every newly available source, by measurement type: years, observations,
#                     sites/reefs, observations at places with no Coracle site within 5 km, >= 10% bleached, observed
#                     CoralTemp DHW (median, range, share >= 4)
# table_gbr_panel:    surveys entering the impact-model refits of 06 (Coracle baseline and same-type repeat-site additions
#                     of 04), by survey type and model region, plus the regional GBR slope of each variant
#Coracle = Population-level surveys incl. single-survey sites (_extravars file, the baseline of 06). DHW: Coracle rows use its DHW; new rows the observed monthly max at the nearest forecast location in the survey
#month (05; Jan-Apr maximum where no survey month is given).
#Run from inside bleaching_additions/exploratory/gbr/ after 02-06 (and 05 all). Output: tables/table_gbr_{sources,panel}.{tex,pdf,jpg}

os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.makedirs("tables",exist_ok=True)
CORACLE="/home/mkotz/Documents/projects/Coracle/bleaching_data_final/"
assert os.path.exists(CORACLE + "Final_Combined_Data_all_levels_01July2026_extravars.csv"),"Coracle bleaching data not found at " + CORACLE

H=pd.read_csv("../../data/gbr/gbr_bleaching_harmonised.csv",low_memory=False)
H=H.merge(pd.read_csv("../../data/gbr/harmonised_obs_dhw.csv")[["source_id","dhw","dhw_basis"]],on="source_id",how="left")
H["pct"]=H.percent_bleached.fillna(H.percent_bleached_converted)
H["new_site"]=~H.coracle_panel_site_within5km.fillna(False).astype(bool)
sub=H.sub_source.fillna("").astype(str)

#Coracle baseline (user decision): Population-level surveys incl. single-survey sites (_extravars file, as 06/12)
P=pd.read_csv(CORACLE + "Final_Combined_Data_all_levels_01July2026_extravars.csv",low_memory=False).rename(columns={"DHW":"dhw"})
P=P[(P.Ecoregion_Name.astype(str).str.contains("Great Barrier Reef")|(P.Latitude_Degrees.between(-25,-9)
	&P.Longitude_Degrees.between(142,155)&(P.Country_Name=="Australia")))&(P.Bleaching_Level=="Population")]

#### Row definitions: (group, label, measurement, mask) ####
def S(src,s=None,dt=None):
	m=H.source==src
	if s is not None:
		m&=sub.str.startswith(s)
	if dt is not None:
		m&=H.data_type==dt
	return m
rows=[
	("Transect (in-water)","JCU in-water transects, 2016 (Hughes et al. 2018)","\\% colonies",S("jcu_hughes2018_nature",dt="transect")),
	("Transect (in-water)","AIMS belt transects (Cantin et al. 2021)$^{a}$","\\% live colonies",S("nesp_twq_5_7_cantin","AIMS20")),
	("Transect (in-water)","UQ deep-reef belt transects (Frade et al. 2018)","\\% live colonies",S("nesp_twq_5_7_cantin","Frade")),
	("Transect (in-water)","Baird belt transects (Cantin et al. 2021)","category 0--4$^{b}$",S("nesp_twq_5_7_cantin","Baird")),
	("Transect (in-water)","XL Catlin Seaview photo-transects (GCBE3)","\\% coral",S("eakin2026_gcbe3","Alberto")),
	("Transect (in-water)","Coral Sea atoll transects, Harrison (GCBE3)","\\% coral",S("eakin2026_gcbe3","Hugo")),
	("Transect (in-water)","Lizard Island transects, Richardson (GCBE3)","\\% coral",S("eakin2026_gcbe3","Laura")),
	("Transect (in-water)","Reef Check Australia (GCBE3)$^{c}$","\\% coral",S("eakin2026_gcbe3","Reef Check")),
	("Transect (in-water)","Heron Island photoquadrats, Perez (GCBE3)","\\% coral",S("eakin2026_gcbe3","Denise")),
	("Transect (in-water)","EcoRRAP photogrammetry, 2022 (\\'Alvarez-Noriega et al. 2025)","\\% live colonies",S("ecorrap_2022_alvareznoriega")),
	("Transect (in-water)","Keppel Islands photo-transects, 2020 (Page et al. 2023)$^{j}$","\\% coral points",S("aims_keppel_2020_page")),
	("Transect (in-water)","AIMS LTMP / MMP photo-transects, Thompson (GCBE3)$^{d}$","\\% of benthos",S("eakin2026_gcbe3","Angus")),
	("Visual in-water","Eye on the Reef RHIS (Cantin et al. 2021)","\\% living coral$^{e}$",S("nesp_twq_5_7_cantin","EoR",dt="other")),
	("Visual in-water","GBRMPA RHIS campaign, 2016 (Cantin et al. 2021)$^{f}$","\\% living coral",S("nesp_twq_5_7_cantin","GBRMPA2016")),
	("Visual in-water","Other in-situ surveys, method unspecified (GCBE3)","\\% coral (or range)",S("eakin2026_gcbe3",dt="other")),
	("Citizen science","Eye on the Reef tourism and rapid surveys","none$^{g}$",H.data_type=="citizen_science"),
	("Aerial","AIMS aerial surveys, 1998 and 2002 (Berkelmans et al. 2004)$^{h}$","category 0--4",S("berkelmans_aerial_1998_2002")),
	("Aerial","JCU aerial survey, 2016 (Hughes et al. 2017)","category 0--4",S("jcu_hughes2018_nature",dt="aerial")),
	("Aerial","JCU aerial survey, 2017 (Hughes et al. 2019)","category 0--4",S("jcu_hughes2018_ncc")),
	("Aerial","AIMS/GBRMPA aerial survey, 2017 (Cantin et al. 2021)","category 0--4",S("nesp_twq_5_7_cantin","AIMS aerial")),
	("Aerial","Aerial survey, 2020 (Hughes et al. 2021)","6 classes$^{i}$",S("hughes2021_mendeley")),
]
covered=np.zeros(len(H),bool)
for r in rows:
	assert not (covered&r[3]).any(),r[1]
	covered|=r[3]
#GCBE3 copies of the AIMS (Cantin) in-water surveys are not counted again (footnote a)
covered|=S("eakin2026_gcbe3","Neal Cantin")
assert covered.all(),H.loc[~covered,["source","sub_source","data_type"]].drop_duplicates()

def years(y):
	y=sorted(set(int(v) for v in y.dropna()))
	if not y:
		return "--"
	parts=[]
	start=prev=y[0]
	for v in y[1:]+[None]:
		if v is not None and v==prev+1:
			prev=v
			continue
		parts.append(str(start) if start==prev else str(start) + "--" + str(prev))
		if v is not None:
			start=prev=v
	return ", ".join(parts)
def n(v):
	return format(int(v),",")
def dhw_cells(d):
	d=d.dropna()
	if len(d)==0:
		return ["--","--"]
	return [format(np.median(d),".1f") + " (" + format(d.min(),".1f") + "--" + format(d.max(),".1f") + ")",format(100*(d>=4).mean(),".0f")]
def b10(p):
	return n((p>=10).sum()) if p.notna().any() else "--"

lines=[]
coracle=["Coracle","Coracle baseline (GCBD Reef Check), Population level","\\% coral",years(P.Date_Year),n(len(P)),n(P.Site_ID.nunique()),"--",
	n((P.Percent_Bleached>=10).sum())]+dhw_cells(P.dhw)
lines.append("\\multicolumn{9}{l}{\\textit{Coracle}} \\\\")
lines.append(" & ".join(coracle[1:]) + " \\\\")
group=None
tot={}
for g,lab,meas,m in rows:
	if g!=group:
		lines.append("\\hline")
		lines.append("\\multicolumn{9}{l}{\\textit{" + g + "}} \\\\")
		group=g
	d=H[m]
	cells=[lab,meas,years(d.year),n(len(d)),n(d.site_id_source.nunique()),n(d.new_site.sum()),b10(d.pct)]+dhw_cells(d.dhw)
	lines.append(" & ".join(cells) + " \\\\")
	if "Thompson" not in lab:
		tot.setdefault(g,[]).append(d)
lines.append("\\hline")
for g,ds in tot.items():
	d=pd.concat(ds)
	lines.append(" & ".join(["\\textbf{All " + g.lower() + "}","",years(d.year),n(len(d)),n(d.site_id_source.nunique()),
		n(d.new_site.sum()),b10(d.pct)]+dhw_cells(d.dhw)) + " \\\\")

def write(name,caption,colspec,header,body,width,number=1):
	tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{""" + width + r"""}
\setcounter{table}{""" + str(number-1) + r"""}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{""" + colspec + r"""}
\hline
""" + header + r"""
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
	open("tables/" + name + ".tex","w").write(tex)
	subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/" + name + ".tex"],check=True,
		stdout=subprocess.DEVNULL)
	subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/" + name + ".pdf","tables/" + name],check=True)
	for ext in ["aux","log"]:
		os.remove("tables/" + name + "." + ext)
	print("Saved tables/" + name + ".{tex,pdf,jpg}")

header=("Source & Measurement & Years & Obs. & Sites & Obs. at & $\\geq$ 10\\% & DHW (\\textdegree C-weeks) & DHW $\\geq$ 4 \\\\\n"
	" & & & & / reefs & new sites & bleached & median (range) & (\\% of obs.) \\\\")
caption=("Great Barrier Reef bleaching observations: the Coracle baseline (Population-level surveys incl. single-survey sites; Great Barrier Reef, Coral Sea and Moreton Bay ecoregions, "
	"Australia) and newly available data, by measurement type. Obs. at new sites: observations with no Coracle panel site "
	"within 5 km. $\\geq$ 10\\% bleached: measured \\%, or the category mid-point where only a category is given. DHW: "
	"observed CoralTemp monthly maximum degree heating weeks in the survey month (Coracle: its DHW; new data: nearest "
	"forecast location; January--April maximum where no survey month is given). Visual in-water: GBRMPA Reef Health and "
	"Impact Surveys (RHIS), 5 m radius plots averaged to sites. "
	"$^{a}$ Includes rows whose bleaching classes do not sum to 100\\% (2 of 57 in 2016, 32 of 40 in 2017); the GCBE3 copies "
	"of these surveys are not counted again. "
	"$^{b}$ Converted to the aerial scale by Cantin et al.\\ (2021). "
	"$^{c}$ 55 of 59 are already in the Coracle data. "
	"$^{d}$ Bleached coral as a percentage of all benthic points, not of coral (inferred); not comparable and not included in the totals. "
	"$^{e}$ Observer's estimate of the percentage of living coral bleached, including pale colonies. "
	"$^{f}$ 200 of the 309 sites duplicate Eye on the Reef RHIS sites. "
	"$^{g}$ Tourism surveys record no total and rapid surveys only none/low. "
	"$^{h}$ Already in GCBD (Donner), without a bleaching level, so not in the Coracle baseline. "
	"$^{i}$ Classes not defined in the data package; not converted. "
	"$^{j}$ April (peak) and post-peak June and October rounds; only April would be used for the impact model. "
	"\\% live colonies: recently dead colonies excluded from the denominator.")
write("table_gbr_sources",caption,"p{7.2cm}llrrrrrr",header,lines,"24cm")

#### Table 2: impact-model panel ####
A=pd.read_csv("../../data/gbr/coracle_additions_surveys.csv").merge(pd.read_csv("../../data/gbr/coracle_additions_dhw.csv")[["source_id","dhw"]],on="source_id")
coral_sea_new=A.Ecoregion_Name=="Coral Sea"
Pg=P[P.Ecoregion_Name.astype(str).str.contains("Great Barrier Reef")]
Pc=P[P.Ecoregion_Name=="Coral Sea"]
def prow(lab,meas,site,yr,pb,dh,typ="--"):
	return " & ".join([lab,meas,years(yr),n(len(site)),n(site.nunique()),n((pb>=10).sum()),dhw_cells(dh)[0],
		n((dh>=4).sum()),n((dh>=8).sum())]) + " \\\\"
body=["\\multicolumn{9}{l}{\\textit{Great Barrier Reef region (regional model)}} \\\\",
	prow("Coracle (Reef Check)","\\% coral",Pg.Site_ID,Pg.Date_Year,Pg.Percent_Bleached,Pg.dhw)]
for t,lab,meas in [("transect","New transect surveys","\\% colonies or coral"),("rhis","New RHIS surveys","\\% living coral (visual)")]:
	d=A[(A.survey_type==t)&~coral_sea_new]
	if len(d):
		body.append(prow(lab,meas,d.Site_ID,d.Date_Year,d.Percent_Bleached,d.dhw))
body+=["\\hline","\\multicolumn{9}{l}{\\textit{Coral Sea ecoregion (SW Pacific regional model)}} \\\\",
	prow("Coracle (Reef Check)","\\% coral",Pc.Site_ID,Pc.Date_Year,Pc.Percent_Bleached,Pc.dhw)]
d=A[(A.survey_type=="transect")&coral_sea_new]
body.append(prow("New transect surveys","\\% coral",d.Site_ID,d.Date_Year,d.Percent_Bleached,d.dhw))
#Regional GBR slope per variant (06)
Sm=pd.read_csv("data/model_outputs/summary.csv")
body+=["\\hline","\\multicolumn{9}{l}{\\textit{Great Barrier Reef regional DHW slope (\\% bleaching per \\textdegree C-week, $\\pm$ s.e.) and observations used}} \\\\"]
for v,lab in [("coracle","Coracle baseline only"),("plus_transect","+ new transect surveys"),("plus_transect_rhis","+ new transect and RHIS surveys")]:
	r=Sm[(Sm.variant==v)&(Sm.model=="GBR")].iloc[0]
	body.append("\\multicolumn{9}{l}{\\quad " + lab + ": " + format(r.estimate,".2f") + " $\\pm$ " + format(r.se,".2f")
		+ " (n = " + n(r.n_used) + ")} \\\\")
header2=("Data & Measurement & Years & Site- & Sites & $\\geq$ 10\\% & DHW median & DHW & DHW \\\\\n"
	" & & & months & & bleached & (range) & $\\geq$ 4 & $\\geq$ 8 \\\\")
caption2=("Great Barrier Reef surveys in the impact models: Coracle baseline (Population-level surveys incl. single-survey sites) and the new surveys at sites with repeat "
	"surveys of the same type (transect or RHIS; sites = 0.5 km clusters split by programme and depth band, $\\leq$ 6 m or "
	"deeper; surveys of a site in the same month averaged to "
	"one site-month, as in the Coracle panel; sites with $\\geq$ 2 site-months), by model region. \\% bleached of live "
	"colonies or coral. Excluded from the new data: AIMS LTMP/MMP photo-transects (\\% of benthos), AIMS belt transects "
	"with inconsistent bleaching classes, post-peak follow-up surveys (Keppel Islands June and October 2020), duplicates "
	"and surveys already in Coracle. DHW as Table 1; DHW $\\geq$ 4 and $\\geq$ 8: numbers of site-months. Slopes: linear "
	"fixed-effects model with site, year and ecoregion $\\times$ month fixed effects; standard errors clustered by survey "
	"year (Conley 200 km is not positive definite for the Great Barrier Reef fits with the new data).")
write("table_gbr_panel",caption2,"p{4.6cm}lllrrrlrr",header2,body,"20cm",number=2)
