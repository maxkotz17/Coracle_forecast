import os
import subprocess
import numpy as np
import pandas as pd
from coracle_utils import FORECAST_PROVINCES
from impact import NO_BLEACHING

#Table (user 2026-11-05): mapping of the coral reef provinces (63, data/impact_regions.csv) to the MEOW realms and provinces
#(Spalding et al. 2007) they are built from. MEOW has no Great Barrier Reef or Caribbean province: the coral reef provinces are
#groups of whole MEOW provinces (the Coral Triangle split by ecoregion). One row per MEOW province: realm, number of MEOW
#ecoregions with forecast locations (ecoregions listed where a province is split), forecast locations, benchmark surveys
#(53's sample, via their forecast location) and surveys at DHW >= 4; per coral reef province the impact-model form (53,
#v2_mixed) and whether it is part of the forecast (coracle_utils.FORECAST_PROVINCES).
#Output: tables/province_mapping.{tex,pdf,jpg}. Run locally.

SPEC="v2_mixed"
I=pd.read_csv("data/impact_regions.csv")
L=pd.read_csv("data/location_regions.csv")
B=pd.read_csv("data/benchmark_bleaching_panel_v2.csv",low_memory=False,usecols=["coord_id","DHW","Date_Year"])
eco=L.set_index("coord_id").ECOREGION
B["ECOREGION"]=B.coord_id.map(eco)
assert B.ECOREGION.notna().all()
key=["impact_region","PROVINCE"]
B=B.merge(I[["ECOREGION"]+key+["REALM"]],on="ECOREGION")
L=L[["coord_id","ECOREGION"]].merge(I[["ECOREGION"]+key+["REALM"]],on="ECOREGION")
form=pd.read_csv("model_outputs/" + SPEC + "/params.csv").query("held_out=='full'").set_index("model").form

ORDER=[("Caribbean","Tropical Atlantic"),("GBR","Great Barrier Reef"),("Coral_Triangle_S","Southern Coral Triangle"),
	("Coral_Triangle_NE","Northern \\& Eastern Coral Triangle"),("NW_Pacific","NW Pacific"),("Western_Indian_Ocean","Western Indian Ocean"),
	("Red_Sea","Red Sea \\& Arabia"),("SW_Pacific","SW Pacific \\& E Indo-Pacific"),("No_model","Tropical Eastern Pacific")]
split=I.groupby("PROVINCE").impact_region.nunique()
split=set(split[split>1].index)
fmt=lambda x:format(int(x),",")
body=[]
tot=dict(loc=0,s=0,s4=0)
for r,lab in ORDER:
	T=I[I.impact_region==r]
	provs=T.groupby(["REALM","PROVINCE"]).size().reset_index().sort_values(["REALM","PROVINCE"])
	model={"linear":"linear","sigmoid":"sigmoid"}.get(form.get(r),"none")
	fc="yes" if r in FORECAST_PROVINCES else "no"
	b=B[B.impact_region==r]
	head=("\\textbf{" + lab + "} & \\multicolumn{3}{l}{\\textit{model: " + model + "; in forecast: " + fc + "; "
		+ str(b.Date_Year[b.DHW>=4].nunique()) + (" year" if b.Date_Year[b.DHW>=4].nunique()==1 else " years")
		+ " with surveys at DHW $\\geq$ 4}} & \\textbf{" + fmt((L.impact_region==r).sum())
		+ "} & \\textbf{" + fmt(len(b)) + "} & \\textbf{" + fmt((b.DHW>=4).sum()) + "} \\\\")
	body.append(head)
	for _,p in provs.iterrows():
		m=(L.impact_region==r)&(L.PROVINCE==p.PROVINCE)
		bb=b[b.PROVINCE==p.PROVINCE]
		ecos=T[T.PROVINCE==p.PROVINCE].ECOREGION.sort_values()
		ecol=(" (" + ", ".join(ecos) + ")") if p.PROVINCE in split else ""
		body.append(" & " + p.REALM + " & \\parbox[t]{6.8cm}{" + p.PROVINCE + ecol + "} & " + str(len(ecos)) + " & " + fmt(m.sum())
			+ " & " + fmt(len(bb)) + " & " + fmt((bb.DHW>=4).sum()) + " \\\\")
	body.append("\\hline")
	tot["loc"]+=(L.impact_region==r).sum()
	tot["s"]+=len(b)
	tot["s4"]+=(b.DHW>=4).sum()
body.append("\\textbf{Total} & & & " + str(len(I)) + " & " + fmt(tot["loc"]) + " & " + fmt(tot["s"]) + " & " + fmt(tot["s4"]) + " \\\\")
assert tot["s"]==len(B)

#MEOW provinces outside the main realm (most forecast locations) of their coral reef province
main=L.groupby("impact_region").REALM.agg(lambda x:x.value_counts().index[0])
cross=I[I.REALM!=I.impact_region.map(main)].drop_duplicates("PROVINCE")
cross_txt="; ".join(p + " (" + r + ")" for p,r in zip(cross.PROVINCE,cross.REALM))
caption=("Coral reef provinces and the MEOW realms and provinces (Spalding et al. 2007) they are built from. Each coral reef "
	"province is a group of whole MEOW provinces, mostly of one realm; MEOW provinces with too few heat-stressed bleaching surveys "
	"for their own impact model ($<$ 40 surveys at DHW $\\geq$ 4 in $<$ 3 years) join a neighbouring group, of the same realm "
	"where one exists. MEOW provinces in a group whose locations lie mainly in another realm: "
	+ cross_txt + ". MEOW has no Great "
	"Barrier Reef or Caribbean province: the Great Barrier Reef is the Northeast Australian Shelf with the East Central Australian "
	"Shelf and Lord Howe and Norfolk Islands, and the Tropical Atlantic comprises all tropical Atlantic provinces. The Coral "
	"Triangle (Western and Eastern Coral Triangle, Sunda Shelf, Java Transitional, Andaman, Sahul Shelf, Northwest and West "
	"Central Australian Shelf) is split by ecoregion into a southern and a northern \\& eastern part with separate impact models; "
	"the Western Coral Triangle is the only MEOW province divided between two coral reef provinces (ecoregions listed). "
	"Ecoregions: MEOW ecoregions with forecast locations. Locations: forecast locations (0.05$^\\circ$ reef cells); surveys: "
	"benchmark bleaching surveys (impact-model sample, by forecast location), and those at DHW $\\geq$ 4. Model: form of the "
	"province's impact model (" + SPEC.replace("_","\\_") + "); in forecast: part of the DHW and bleaching forecasts and their "
	"validation (Tropical Eastern Pacific: no impact model; Red Sea \\& Arabia: model predicts $\\sim$0; SW Pacific \\& E "
	"Indo-Pacific: no bleaching skill beyond the climatology at seasonal leads).")
tex=(r"""\documentclass[border=12pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{caption}
\captionsetup{font=small,labelfont=bf}
\begin{document}
\begin{minipage}{24cm}
\captionof{table}{""" + caption + r"""}
\centering
\footnotesize
\begin{tabular}{lllrrrr}
\hline
Coral reef province & MEOW realm & MEOW province & Ecoregions & Locations & Surveys & DHW $\geq$ 4 \\
\hline
""" + "\n".join(body) + r"""
\hline
\end{tabular}
\end{minipage}
\end{document}
""")
os.makedirs("tables",exist_ok=True)
name="tables/province_mapping"
open(name + ".tex","w").write(tex)
subprocess.run(["pdflatex","-interaction=nonstopmode","-output-directory","tables",name + ".tex"],check=True,stdout=subprocess.DEVNULL)
subprocess.run(["pdftoppm","-jpeg","-r","300","-singlefile",name + ".pdf",name],check=True)
for ext in ["aux","log"]:
	os.remove(name + "." + ext)
print("Saved " + name + ".{tex,pdf,jpg}")
