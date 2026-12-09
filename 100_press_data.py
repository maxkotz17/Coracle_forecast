import sys
import os
import json
import numpy as np
import pandas as pd
import shapely
from coracle_utils import LATEST_INIT,N_REAL,forecast_cells,reef_weights
from skillplots import rlab
from impact import Impact

#Press-figure data (user 2026-12-02): every number drawn in the press figures, as plain files for the press team's graphic designer,
#written once per initialisation to press/<init>/data/ (press/100_plot_press_figure.py plots from these files only):
# timeseries_<rule>.csv    one row per province x month x series: % of coral reef area with severe bleaching (heat-driven bleaching
#                          >= 30% of colonies) under forecast rule <rule>; series = observed, observed_without_warming (Aug-Oct 2026,
#                          Tropical Atlantic May-Oct 2026; 99), forecast, forecast_without_warming (latest initialisation, lead months 1-7, 19's region time series)
# headline_<rule>.csv      per province: peak % of reef area of the forecast and of the forecast without warming ("Up to X% of reefs
#                          (Y% without warming)"); Tropical Atlantic: also the % of reef area at risk at ANY time in May-October 2026 from
#                          observed heat stress, with and without warming (112), which is the header of its time series
# map_forecast_likelihood.csv   0.25 deg cells: likelihood (%) of severe bleaching at any time in lead months 2-7 = median over the
#                          cell's reef locations of the fraction of the 1000 realisations (51 members x warming-slope samples x impact-model
#                          parameter draws) reaching 30% (19's P_Bleaching30_fact); the same for both rules
#                          Western Indian Ocean, Coral Triangle and GBR only (Tropical Atlantic: next file).
#                          likelihood_pct = the forecast; likelihood_without_warming_pct = the same forecast without current global warming
# map_caribbean_likelihood_observed2026.csv   0.25 deg cells of the Caribbean: likelihood (%) of severe bleaching at any time in May-October
#                          2026 given the OBSERVED heat stress (not a forecast) = median over the cell's reef locations of the fraction of
#                          the 1000 impact-model parameter draws reaching 30% at the peak observed monthly DHW (peak_dhw, 88).
#                          likelihood_pct = with the observed heat stress; likelihood_without_warming_pct = with current global warming
#                          removed from the observed temperatures (1000 parameter draws x warming-slope samples, 112)
# heat_stress_timeseries.csv   (user 2026-12-09, press version of Figure 1a) % of coral reef area exposed to heat stress (DHW >= 4 degC-weeks) per month
#                          since January 2015 (98, five forecast provinces, 50% of members 0-24); series = observed (CoralTemp), hindcast (every
#                          earlier initialisation, lead months 1-7, only target months up to the last observed month) and forecast (latest
#                          initialisation, lead months 1-7); initialisation / lead_month empty for observed. Plotted by press/101_plot_heat_stress_figure.py
# coral_region_outlines.geojson   smoothed outlines of the coral reef provinces (lon / lat): Western Indian Ocean, Coral Triangle (minus its
#                          neighbours), GBR (2 deg buffer, 6 deg closing of all reef locations) and Caribbean (map box only, 0.6 / 1.5 deg)
# README.txt               this description
#Rules (user 2026-12-02: both versions stored and plotted the same way): p50 = a reef location counts as severely bleached when >= 50%
#of the realisations reach 30% (conservative lower bound); kn = when the fraction reaches the k tuned per province and lead month to a
#frequency bias of 1 in the hindcasts (the main product of the paper, Figure 2). Observed series use
#the same rule on observed DHW (lead-0 k for kn).
#Update 2026-12-06 (user): only reef cells with Coral/Algae habitat (Allen Coral Atlas) are shown; no NW Pacific (its bleaching model does not reach 30%, so there is no
#severe-bleaching forecast there). File names unchanged: suffix kn = the tuned k (now simply the k tuned at 30%, rule "k" of 19 / 99).
#Update 2026-12-08 (user): Caribbean map = likelihood of severe bleaching from the observed DHW of May-October 2026; the central estimate of % bleached and the
#Caribbean part of the forecast likelihood map were dropped. "At risk of severe bleaching" = tuned k (kn) in every province, observed or forecast.
#Figures in ../figures/: "at risk" = kn (solid lines), "at high risk" = p50 (dashed lines, only in the files with suffix _high_risk).
#Usage: python 100_press_data.py [tag, default <LATEST_INIT>_dGMT2025_coraltemp] [spec, default v2_mixed]

tag=next((a for a in sys.argv[1:] if a.startswith("20")),LATEST_INIT + "_dGMT2025_coraltemp")
SPEC=next((a for a in sys.argv[1:] if a in ("v2_mixed","v2_linear")),"v2_mixed")
OUT="press/" + tag[:7] + ("" if SPEC=="v2_mixed" else "_" + SPEC) + "/data/"
os.makedirs(OUT,exist_ok=True)
RULES={"p50":"at high risk: at least 50% of realisations reach severe bleaching","kn":"at risk: tuned k (main product, frequency bias 1 in the hindcasts)"}
FOCUS=["Western_Indian_Ocean","Coral_Triangle","GBR"]
ALL=FOCUS+["Caribbean"]
SRC={"p50":"p50","kn":"k"}               #file suffix -> rule of 19 / 99
EXT_CA=[-98,-58,8,31]                   #Caribbean map box: Gulf of Mexico, Florida and the Bahamas included
OBS_FROM={"Caribbean":"2026-05-01"}      #observed months shown before the forecast: from August 2026, Tropical Atlantic its whole season (user 2026-12-08)
res=0.25
LA=pd.read_csv("data/location_regions.csv")
def cells(D):
	D=D.copy()
	D["lat"]=np.floor(D.lat/res)*res+res/2
	D["lon"]=np.floor(D.lon/res)*res+res/2
	return D
def inbox(D,ext):
	return D[(D.lon>=ext[0])&(D.lon<=ext[1])&(D.lat>=ext[2])&(D.lat<=ext[3])]

#### Time series and headlines, one file per rule (same columns) ####
T=pd.read_csv("data/region_timeseries_pixels_" + tag + "_" + SPEC + ".csv")
T=T[(T.variable=="Bleaching")&(T.threshold==30)&T.region.isin(ALL)]
O=pd.read_csv("data/obs_cf_2026_" + SPEC + ".csv")
O=O[(O.variable=="Bleaching")&(O.threshold==30)&O.region.isin(ALL)&(O.month>=O.region.map(OBS_FROM).fillna("2026-08-01"))]
SEASON=pd.read_csv("data/obs_central_2026_Caribbean.csv").query("threshold==30 and window=='2026-05/2026-10'").set_index(["rule","scenario"]).value
for rule in RULES:
	f=T[T.rule==SRC[rule]].assign(series=lambda d:d.scenario.map({"fact":"forecast","cf":"forecast_without_warming"}),pct=lambda d:d["median"])
	o=O[O.rule==SRC[rule]].assign(series=lambda d:d.scenario.map({"fact":"observed","cf":"observed_without_warming"}))
	assert len(f) and len(o),rule
	S=pd.concat([o,f])[["region","month","series","pct"]]
	S.insert(1,"province",S.region.map(rlab))
	S["pct_reef_area"]=S.pop("pct").round(2)
	S=S.sort_values(["region","series","month"])
	S.to_csv(OUT + "timeseries_" + rule + ".csv",index=False)
	H=f.groupby(["region","series"]).pct.max().unstack()
	H=pd.DataFrame({"province":H.index.map(rlab),"peak_forecast_pct":H.forecast.round(1),
		"peak_forecast_without_warming_pct":H.forecast_without_warming.round(1)}).loc[ALL]
	for c,scen in [("observed_may_oct_2026_pct","fact"),("observed_may_oct_2026_without_warming_pct","cf")]:
		H[c]=pd.Series({"Caribbean":round(SEASON[(SRC[rule],scen)],1)})
	H.to_csv(OUT + "headline_" + rule + ".csv",index_label="region")
	print(rule,"\n",H.round(0).to_string())

#### Maps (rule-free) ####
LIK={"likelihood_pct":"fact","likelihood_without_warming_pct":"cf"}
P=cells(pd.read_csv("data/pixel_metrics_" + tag + "_" + SPEC + ".csv").query("valid_Bleaching30 and region in @FOCUS"))
MP=P.groupby(["region","lat","lon"])[["P_Bleaching30_fact","P_Bleaching30_cf"]].median().reset_index()
for c,v in LIK.items():
	MP[c]=(100*MP.pop("P_Bleaching30_" + v)).round(1)
MP.insert(1,"province",MP.region.map(rlab))
MP.to_csv(OUT + "map_forecast_likelihood.csv",index=False)
X=pd.read_parquet("data/obs_dhw_nino_windows.parquet")
X=X[(X.month>="2026-05-01")&(X.month<="2026-10-01")]
OB=LA[(LA.region=="Caribbean")&forecast_cells(LA.coord_id.values,LA.region.values)].set_index("coord_id").join(X.groupby("coord_id").dhw.max().rename("peak_dhw"),how="inner").dropna(subset=["peak_dhw"])
IM=Impact(SPEC)
B=IM.bleach(np.broadcast_to(OB.peak_dhw.values[:,None],(len(OB),N_REAL)),np.full(len(OB),"Caribbean"),eps=IM.draws(N_REAL,np.random.default_rng(42)))     #draws as 19 / 99
OB["likelihood_pct"]=100*(B>=30).mean(1)        #bleaching increases with DHW, so the peak month gives the likelihood at any time of the season
Q=pd.read_csv("data/obs_likelihood_2026_Caribbean.csv").set_index("coord_id").reindex(OB.index)        #112 (HPC): the same with and without current warming
assert np.abs(100*Q.P30_fact-OB.likelihood_pct).max()<0.11
OB["likelihood_without_warming_pct"]=100*Q.P30_cf
k0=pd.read_csv("model_outputs/" + SPEC + "/t30/bleaching_agreement_k_regional_allyears.csv").set_index(["group","lead"]).k[("Caribbean",0)]
w=reef_weights(OB.index.values)
assert abs(100*w@(OB.likelihood_pct>=100*k0)/w.sum()-SEASON[("k","fact")])<0.05        #map and time-series header (112) agree
MO=inbox(cells(OB),EXT_CA).groupby(["lat","lon"])[["peak_dhw"]+list(LIK)].median().reset_index()
MO["peak_dhw"]=MO.peak_dhw.round(2)
MO[list(LIK)]=MO[list(LIK)].round(1)
MO.to_csv(OUT + "map_caribbean_likelihood_observed2026.csv",index=False)

#### Heat stress since 2015 (Figure 1a, press version) ####
G=pd.read_csv("data/skill/global_extent_by_init.csv",parse_dates=["init","target"]).query("threshold==4 and target>='2015-01-01'")
I=pd.Timestamp(tag[:7] + "-01")
assert (G.init==I).any(),"98's extent series lacks the initialisation " + tag[:7]
Ob=G.dropna(subset=["obs_pct"]).drop_duplicates("target")
Hc=G[(G.init<I)&(G.target<=Ob.target.max())]
Fc=G[G.init==I]
HS=pd.concat([Ob.assign(series="observed",init=pd.NaT,lead_month=np.nan,pct=Ob.obs_pct),Hc.assign(series="hindcast",pct=Hc.fc_pct),
	Fc.assign(series="forecast",pct=Fc.fc_pct)])
HS=pd.DataFrame({"series":HS.series,"initialisation":HS.init.dt.strftime("%Y-%m"),"lead_month":HS.lead_month.astype("Int64"),
	"month":HS.target.dt.strftime("%Y-%m-%d"),"pct_reef_area":HS.pct.round(2)})
HS=HS.sort_values(["initialisation","month"],na_position="first").sort_values("series",key=lambda s:s.map({"observed":0,"hindcast":1,"forecast":2}),kind="stable")
HS.to_csv(OUT + "heat_stress_timeseries.csv",index=False)

#### Province outlines ####
def envelope(reg,buf,close,ext=None):
	x=LA[LA.region==reg]
	if ext is not None:
		x=inbox(x,ext)
	p=np.unique(np.round(np.c_[x.lon,x.lat]*2)/2,axis=0)       #0.5 deg grid first (fast)
	return shapely.union_all(shapely.buffer(shapely.points(p),buf,quad_segs=4)).buffer(close).buffer(-close).simplify(0.05 if ext else 0.2)
ENV={reg:envelope(reg,2,6) for reg in FOCUS}
ENV["Caribbean"]=envelope("Caribbean",0.6,1.5,EXT_CA)          #tighter: the global smoothing spans the whole Gulf at this scale
#Coral Triangle minus its neighbours, so outlines meet instead of crossing (Torres Strait, Andaman Sea / Bay of Bengal)
ENV["Coral_Triangle"]=ENV["Coral_Triangle"].difference(shapely.union_all([ENV["GBR"],ENV["Western_Indian_Ocean"]]))
#Western Indian Ocean as one outline (user 2026-12-08): its Myanmar reefs joined to Sri Lanka by a band across the Bay of Bengal (no reefs in it),
#corners rounded; never into the Coral Triangle (only a reef-free sliver of its outline at 91E, 15N is cut off)
ENV["Coral_Triangle"]=ENV["Coral_Triangle"].difference(shapely.box(90,14.68,91.5,16))
w=ENV["Western_Indian_Ocean"]
band=shapely.LineString([(81.5,10.5),(92.5,16.5)]).buffer(2)
ENV["Western_Indian_Ocean"]=w.union(w.union(band).buffer(2).buffer(-2).intersection(shapely.box(79,5,97,24)).difference(ENV["Coral_Triangle"])).simplify(0.2)
assert ENV["Western_Indian_Ocean"].geom_type=="Polygon"
gj={"type":"FeatureCollection","features":[{"type":"Feature","properties":{"region":r,"province":rlab[r]},
	"geometry":json.loads(shapely.to_geojson(g))} for r,g in ENV.items()]}
json.dump(gj,open(OUT + "coral_region_outlines.geojson","w"))

#### README ####
src=open(__file__).read().split("#Usage")[0]
txt=("Data of the press figures, initialisation " + tag[:7] + " (" + SPEC + "), written by 100_press_data.py.\n"
	"All percentages are % of coral reef area (Allen Coral Atlas Coral/Algae area). Severe bleaching = heat-driven bleaching of at least 30%\n"
	"of coral colonies. Heat stress = Degree Heating Weeks (DHW) of at least 4 degC-weeks.\n"
	"'Without warming' = the same forecast with the local sea-surface warming associated with current global warming removed.\n"
	"Months are the first day of each calendar month. Rules: " + "; ".join(k + " = " + v for k,v in RULES.items()) + ".\n\n"
	+ "\n".join(l[1:] for l in src.splitlines() if l.startswith("#") and not l.startswith("#!")))
open(OUT + "README.txt","w").write(txt + "\n")
print("Saved",OUT,sorted(os.listdir(OUT)))
