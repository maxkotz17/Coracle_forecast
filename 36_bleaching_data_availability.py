import numpy as np
import pandas as pd
import matplotlib
from figstyle import WIDTH,LETTER,apply as apply_figstyle
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skillplots import roc_panel,region_roc_series
apply_figstyle()

#Bleaching survey availability per region (MEOW regions, as 31) in El Nino windows (ONI events extended by
#6 months, by survey month) and outside them: surveys, surveys with >= 10% bleaching, sites, survey years.
#Population-level surveys with forecast DHW at all leads (the sample of 31). Also: surveys per El Nino event, and
#a figure of per-region bleaching ROC (as Fig. 1e) for all years vs El Nino windows only (31 _elnino output).
#Run locally.

D="data/bleach_validation/"
S=pd.read_csv(D + "surveys_allpop.csv",low_memory=False).merge(pd.read_csv(D + "survey_clim_dhw.csv"),on="survey")
F=pd.read_parquet(D + "survey_forecast_dhw_allpop.parquet",columns=["survey","lead_month"])
#As 31: surveys with observed, climatological and forecast DHW at all 7 leads
full=F.drop_duplicates().groupby("survey").lead_month.nunique()
S=S[S.survey.isin(full[full==7].index)&S.obs_cell.notna()&S.clim_dhw.notna()]
S=S.merge(pd.read_csv("data/location_regions.csv")[["coord_id","region"]],on="coord_id",how="left")
t=pd.PeriodIndex.from_fields(year=S.Date_Year,month=S.Date_Month,freq="M")
windows={"1997/98":("1996-11","1998-11"),"2009/10":("2009-01","2010-10"),"2015/16":("2014-05","2016-11"),"2023/24":("2022-11","2024-10")}
S["event"]="non-El Nino"
for k,(a,c) in windows.items():
	S.loc[(t>=pd.Period(a,"M"))&(t<=pd.Period(c,"M")),"event"]=k
S["period"]=np.where(S.event=="non-El Nino","non-El Nino","El Nino")
S["bleached"]=S.Percent_Bleached>=10

def summarise(g):
	return pd.Series({"surveys":len(g),"bleached_10pct":int(g.bleached.sum()),"pct_bleached":round(100*g.bleached.mean(),1),
		"sites":g.Site_ID.nunique(),"years":g.Date_Year.nunique(),
		"year_list":" ".join(str(y) for y in sorted(g.Date_Year.unique()))})

T=pd.concat([S.groupby(["region","period"]).apply(summarise),
	S.groupby("period").apply(summarise).assign(region="All").set_index("region",append=True).swaplevel()])
T.to_csv("tables/bleaching_survey_availability.csv")
pd.set_option("display.width",250)
print(T.drop(columns="year_list").to_string())
print()
print(T.year_list.to_string())

#Surveys (bleached >= 10%) per El Nino event
E=S[S.period=="El Nino"].groupby(["region","event"]).apply(lambda g:str(len(g)) + " (" + str(int(g.bleached.sum())) + ")").unstack(fill_value="0 (0)")
E.to_csv("tables/bleaching_survey_availability_events.csv")
print()
print("Surveys (with >= 10% bleaching) per El Nino event")
print(E.to_string())

#Per-region bleaching ROC: all years (Fig. 1e) vs El Nino windows only
fig,axs=plt.subplots(1,2,figsize=(WIDTH,2.9),sharey=True)
for i,(ax,f) in enumerate(zip(axs,["bleaching_roc_by_region.csv","bleaching_roc_by_region_elnino.csv"])):
	roc_panel(ax,region_roc_series(pd.read_csv("model_outputs/" + f)),"ROC area (bleaching ≥ 10%)" if i==0 else "")
	ax.set_ylim(0.3,1.0)
	ax.spines[["top","right"]].set_visible(False)
	ax.grid(axis="y",color="0.92",lw=0.5)
	ax.text(-0.02,1.04,"ab"[i],transform=ax.transAxes,fontweight="bold",fontsize=LETTER,ha="right")
axs[0].legend(frameon=False,loc="upper center",ncol=3,fontsize=6,columnspacing=0.8,handlelength=1.5,bbox_to_anchor=(0.55,1.02))
fig.tight_layout()
fig.savefig("figs/hindcast_validation/bleaching_roc_by_region_elnino.png",dpi=300)
print("Saved figs/hindcast_validation/bleaching_roc_by_region_elnino.png")
