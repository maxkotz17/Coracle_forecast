import subprocess
import numpy as np
import pandas as pd

#Table of the data sources of the benchmark bleaching dataset (data/benchmark_bleaching_panel_v2.csv of 53 = the v2
#impact-model sample): per source, the number of sites and surveys (site-months), years, DHW and % bleached (range and
#mean) and the coral reef provinces covered, with a link to each source. Sources within the addition folders are told apart
#from their own files (gbr_external survey type and source, Hawaii metric, NW Pacific dataset, Atlantic programme).
#Output: tables/benchmark_sources_table.{tex,pdf,jpg}. Run locally after 53.

B=pd.read_csv("data/benchmark_bleaching_panel_v2.csv",low_memory=False)
key=["Site_ID","Date_Year","Date_Month"]
def lookup(f,col):
	A=pd.read_csv(f,low_memory=False)
	A["Date_Month"]=A.Date_Month.astype(int)
	return B[key].merge(A[key + [col]].drop_duplicates(key),on=key,how="left")[col].values
B["Date_Month"]=B.Date_Month.astype(int)
gsrc=lookup("gbr_external/data/coracle_additions_surveys.csv","source")
hmet=lookup("hawaii_external/data/hawaii_additions_surveys.csv","metric")
nset=lookup("nwpacific_external/data/nwp_additions_surveys.csv","dataset")
aprog=lookup("Atlantic_external/data/atl_additions_surveys.csv","programme")
d=B.dataset.values
B["src"]=np.select([d=="Coracle_GCBD",d=="Coracle_Mermaid",d=="fiji",
	d=="gbr_external_aerial",d=="gbr_external_rhis",(d=="gbr_external_transect")&(gsrc=="eakin2026_gcbe3"),d=="gbr_external_transect",
	(d=="hawaii")&(hmet=="gcbe3_pct"),d=="hawaii",(d=="nwpacific")&(nset=="GCBE3"),d=="nwpacific",
	(d=="atlantic")&(aprog=="Florida Reef Resilience Program"),d=="atlantic",d=="noaa_crw"],
	["gcbd","mermaid","mermaid_fiji","gbr_aerial","rhis","gcbe3","aims_inwater","gcbe3","hcbc","gcbe3","moni1000","frrp","noaa","noaa"],"other")
assert (B.src!="other").all(), B[B.src=="other"].dataset.value_counts()

#Source: label, link(s), group (Coracle panel / additions)
SRC={"gcbd":("Global Coral Bleaching Database (van Woesik \\& Kratochwill 2022)",[("BCO-DMO","https://www.bco-dmo.org/dataset/773466")],"Coracle"),
	"mermaid":("MERMAID",[("datamermaid.org","https://datamermaid.org")],"Coracle"),
	"gbr_aerial":("GBR aerial surveys (AIMS 1998, 2002, 2017; JCU 2016, 2017, 2020)",
		[("AIMS 1998/2002","https://eatlas.org.au/data/uuid/2a17791d-8175-481b-8d31-c25f02e66ef6"),("JCU 2016","https://doi.org/10.4225/28/5a725ee7548a7"),
		("JCU 2017","https://doi.org/10.25903/5beb6e4173f88"),("2020","https://doi.org/10.17632/tncdys47mh.3"),
		("AIMS 2017","https://eatlas.org.au/data/uuid/2805dd6c-1391-4df4-8137-e2a97f35a254")],"Additions"),
	"rhis":("GBRMPA Eye on the Reef RHIS 2015--2017 (Cantin et al. 2021)",[("eAtlas","https://eatlas.org.au/data/uuid/2805dd6c-1391-4df4-8137-e2a97f35a254")],"Additions"),
	"aims_inwater":("AIMS in-water transects 2016--2017 (Cantin et al. 2021)",[("eAtlas","https://eatlas.org.au/data/uuid/2805dd6c-1391-4df4-8137-e2a97f35a254")],"Additions"),
	"gcbe3":("GCBE3 global bleaching database 2014--2017 (Eakin et al. 2026)",[("Nat. Commun.","https://doi.org/10.1038/s41467-025-67506-w")],"Additions"),
	"hcbc":("Hawai\\okina i Coral Bleaching Collaborative 2014, 2015, 2019",[("HCBC data","https://hcbc-uhm.hub.arcgis.com/pages/data")],"Additions"),
	"moni1000":("Japan Ministry of the Environment Monitoring Sites 1000, 2003--2017",
		[("Biodiversity Center of Japan","https://www.biodic.go.jp/moni1000/findings/data/index_file_coralreefs.html")],"Additions"),
	"noaa":("NOAA CRW Global Coral Bleaching Database (Spady et al.)",[("Coral Reef Watch","https://coralreefwatch.noaa.gov")],"Additions"),
	"frrp":("Florida Reef Resilience Program DRM 2005--2024",[("coraldrm.org","https://www.coraldrm.org")],"Additions"),
	"mermaid_fiji":("MERMAID top-up (Fiji 2025--2026)",[("datamermaid.org","https://datamermaid.org")],"Additions")}
REG={"Caribbean":"TA","GBR":"GBR","NW_Pacific":"NWP","SW_Pacific":"SWP","Coral_Triangle_S":"SCT","Coral_Triangle_NE":"NECT",
	"Western_Indian_Ocean":"WIO","Red_Sea":"RSA","No_model":"TEP"}

def rng(x,fmt):
	return fmt.format(x.min()) + "--" + fmt.format(x.max()) + " (" + fmt.format(x.mean()) + ")"
def row(g,label,links):
	regs=[REG[r] for r in REG if r in set(g.region)]
	reg="all" if len(regs)>=8 else ", ".join(regs)
	yrs=str(g.Date_Year.min()) + ("" if g.Date_Year.min()==g.Date_Year.max() else "--" + str(g.Date_Year.max()))
	lk=", ".join("\\href{" + u + "}{" + t + "}" for t,u in links)
	return (label + " & " + lk + " & " + reg + " & " + f"{g.Site_ID.nunique():,}" + " & " + f"{len(g):,}" + " & " + yrs + " & "
		+ rng(g.DHW,"{:.1f}") + " & " + rng(g.Percent_Bleached,"{:.0f}") + " \\\\")
rows=[]
for grp,head in [("Coracle","Coracle panel (Kotz et al. 2026)"),("Additions","Additions (this study)")]:
	rows.append("\\multicolumn{8}{l}{\\textit{" + head + "}} \\\\")
	ks=[k for k in SRC if SRC[k][2]==grp]
	ks=sorted(ks,key=lambda k:-(B.src==k).sum())
	for k in ks:
		rows.append(row(B[B.src==k],SRC[k][0],SRC[k][1]))
	sub=B[B.src.isin(ks)]
	rows.append("\\quad Subtotal & & & " + f"{sub.Site_ID.nunique():,}" + " & " + f"{len(sub):,}" + " & & & \\\\")
	rows.append("\\hline")
total=row(B,"\\textbf{Total}",[])

tex=r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\usepackage{array}
\usepackage[colorlinks=true,urlcolor=blue]{hyperref}
\captionsetup{font=small,labelfont=bf}
\newcommand{\okina}{\textquoteleft}
\begin{document}
\begin{minipage}{26cm}
\captionof{table}{Sources of the benchmark bleaching dataset (the sample of the impact models): population-level surveys,
one per site and month. Sites: Coracle sites, or new sites defined as 0.5~km clusters of survey positions within a
programme and depth band (GBR aerial surveys: reefs). DHW: observed CoralTemp degree heating weeks in the survey month
($^\circ$C-weeks); bleaching: \% of colonies or of coral cover bleached; range (mean). Additions: only sites with at least two
site-months; literal copies of records in any other source, post-peak surveys (DHW below half of the 6-month peak of at
least 4) and documented post-peak rounds excluded. The Fiji top-up surveys are at existing Coracle sites (sites counted once in the
total). Coral reef provinces: TA Tropical Atlantic, GBR Great Barrier Reef, NWP NW
Pacific, SWP SW Pacific \& E Indo-Pacific, SCT Southern Coral Triangle, NECT Northern \& Eastern Coral Triangle, WIO
Western Indian Ocean, RSA Red Sea \& Arabia, TEP Tropical Eastern Pacific.}
\centering
\small
\begin{tabular}{>{\raggedright\arraybackslash}p{6.2cm}>{\raggedright\arraybackslash}p{4.3cm}>{\raggedright\arraybackslash}p{2.6cm}rrlll}
\hline
Source & Data & Regions & Sites & Surveys & Years & DHW & Bleaching (\%) \\
\hline
""" + "\n".join(rows) + "\n" + total + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
"""
open("tables/benchmark_sources_table.tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables","tables/benchmark_sources_table.tex"],check=True,
	stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile","tables/benchmark_sources_table.pdf","tables/benchmark_sources_table"],check=True)
for ext in ["aux","log","out"]:
	subprocess.run(["rm","-f","tables/benchmark_sources_table." + ext])
print(B.groupby("src").agg(n=("DHW","size"),sites=("Site_ID","nunique")).to_string())
print("Saved tables/benchmark_sources_table.{tex,pdf,jpg}")
