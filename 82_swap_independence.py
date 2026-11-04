import sys
import numpy as np
import pandas as pd
from impact import threshold_arg
from skillplots import leads,rlab

#EXPLORATORY (user 2026-11-04): can the paired swap test of the aggregate SEDI (Figure 1 b, e: tuned rule vs the flat
#LOYO climatology) use smaller blocks than whole years? The swap test is valid if the swapped units are independent under
#the null. Units = year x coral reef province; the forecast-minus-climatology SEDI difference is decomposed into the exact
#effect of swapping each unit alone, d_u = (diff - diff with unit u swapped) / 2 (the test statistic is close to linear in
#these: diff after swapping a set S ~ diff - 2 sum_S d_u). Then
# 1 independence across provinces within years: for every pair of provinces the uncentred correlation over years of their
#   d (the quantity that enters the year-swap null variance), p-value from random sign flips of one province's d per year
#   (independent signs = what province-year swaps assume); and the share of the year-swap null variance that comes from
#   cross-province terms (0 if provinces were independent)
# 2 the swap test itself with blocks fixed a priori by ocean basin: whole years (current), Atlantic | Indian Ocean |
#   Pacific (GBR, NW Pacific, both Coral Triangle provinces) per year, Atlantic | Indian Ocean | GBR | W Pacific per year,
#   and province-years: 95th percentile of the null and p-value per lead
#DHW: counts of 76 (`unitsonly`, skill/dhw_unit_counts.npz, copy to data/skill/): tuned k (sedi_k, Figure 1 b) and within
#province-months (sedi_within, purple in d; groups lie within a province-month, so the swap is exact). Bleaching: 47/75
#survey files, tuned k of 41 (Figure 1 e), calendar years as in 75.
#Outputs: model_outputs/<spec>/swap_independence_{tests,pairs}.csv. Usage: python 82_swap_independence.py [spec]

SPEC=sys.argv[1] if len(sys.argv)>1 else "v2_mixed"
OUT="model_outputs/" + SPEC + "/"
NPERM=4000
QQ=0.95
rng=np.random.default_rng(21)
PROV=["Caribbean","Western_Indian_Ocean","GBR","NW_Pacific","Coral_Triangle_S","Coral_Triangle_NE"]
GROUPINGS={"year":{p:0 for p in PROV},
	"basin3":{"Caribbean":0,"Western_Indian_Ocean":1,"GBR":2,"NW_Pacific":2,"Coral_Triangle_S":2,"Coral_Triangle_NE":2},
	"basin4":{"Caribbean":0,"Western_Indian_Ocean":1,"GBR":2,"NW_Pacific":3,"Coral_Triangle_S":3,"Coral_Triangle_NE":3},
	"province":{p:i for i,p in enumerate(PROV)}}

def sedi(h,fa,npos,nneg):
	with np.errstate(divide="ignore",invalid="ignore"):
		H,F=h/npos,fa/nneg
		lH,lF,l1H,l1F=np.log(H),np.log(F),np.log(1-H),np.log(1-F)
		return (lF-lH-l1F+l1H)/(lF+lH+l1F+l1H)

def analyse(name,lead,hF,fF,hC,fC,npos,nneg):
	"""Arrays (year, province) of hits / false alarms of forecast and climatology and events / non-events."""
	NP,NN=npos.sum(),nneg.sum()
	diff=lambda hf,ff,hc,fc:sedi(hf,ff,NP,NN)-sedi(hc,fc,NP,NN)
	T=[a.sum() for a in (hF,fF,hC,fC)]
	obs=diff(*T)
	dh,df=hC-hF,fC-fF                                      #swapping a unit moves these counts from climatology to forecast
	d=(obs-diff(T[0]+dh,T[1]+df,T[2]-dh,T[3]-df))/2         #(year, province)
	rows=[]
	for g,gm in GROUPINGS.items():
		code=np.array([gm[p] for p in PROV])
		nb=code.max()+1
		used=np.zeros((d.shape[0],nb),bool)
		for b in range(nb):
			used[:,b]=(npos[:,code==b]+nneg[:,code==b]).sum(1)>0
		fl=rng.random((NPERM,)+used.shape)<0.5
		S=fl[:,:,code].astype(float)                       #(perm, year, province)
		null=diff(T[0]+(S*dh).sum((1,2)),T[1]+(S*df).sum((1,2)),T[2]-(S*dh).sum((1,2)),T[3]-(S*df).sum((1,2)))
		blk=np.stack([d[:,code==b].sum(1) for b in range(nb)],1)
		rows.append(dict(data=name,lead=lead,blocks=g,n_blocks=int(used.sum()),diff=obs,null_q=np.nanquantile(null,QQ),
			null_sd=np.nanstd(null),p_value=(np.sum(null>=obs)+1)/(np.isfinite(null).sum()+1),significant=bool(obs>np.nanquantile(null,QQ)),
			cross_share=1-(blk**2).sum()/(d.sum(1)**2).sum()))
	#cross_share = share of the year-swap null variance from cross terms between these blocks (what the smaller blocks
	#leave out; ~0 if the blocks are independent, negative where they offset each other)
	prs=[]
	for i in range(len(PROV)):
		for j in range(i+1,len(PROV)):
			a,b=d[:,i],d[:,j]
			den=np.sqrt((a**2).sum()*(b**2).sum())
			if den==0:
				continue
			r=(a*b).sum()/den
			sg=np.where(rng.random((NPERM,len(b)))<0.5,-1,1)
			rn=(a[None]*b[None]*sg).sum(1)/den
			top=np.argsort(-np.abs(a*b))[:2]
			prs.append(dict(data=name,lead=lead,a=PROV[i],b=PROV[j],r=r,p_value=(np.sum(np.abs(rn)>=abs(r))+1)/(NPERM+1),
				share_top2_years=np.abs(a*b)[top].sum()/max(np.abs(a*b).sum(),1e-300)))
	return rows,prs,d

rows,prs,D=[],[],{}
#### DHW (76 unitsonly) ####
import os
HAVE_DHW=os.path.exists("data/skill/dhw_unit_counts.npz")
if HAVE_DHW:
	Z=np.load("data/skill/dhw_unit_counts.npz",allow_pickle=True)
	rn=list(Z["rnames"])
	ci=[rn.index(p) for p in PROV]
for metric in (["sedi_k","sedi_within"] if HAVE_DHW else []):
	for l in range(1,8):
		cf,cc,pn=(Z[metric + s + str(l)][:,ci] for s in ["_f","_c","_pn"])
		r_,p_,d=analyse("DHW " + metric,l,cf[...,0],cf[...,1],cc[...,0],cc[...,1],pn[...,1],pn[...,0])
		rows+=r_
		prs+=p_
		D[("DHW " + metric,l)]=pd.DataFrame(d,index=Z["years"],columns=PROV)

#### Bleaching (47/75 files, tuned k of 41 as 75's sedi_P2) ####
P=pd.read_parquet(OUT + "survey_prob.parquet")
C=pd.read_parquet(OUT + "clim_loyo_survey.parquet").set_index("survey").loc[P.survey]
y=P.y.values.astype(bool)
yr=P.Date_Year.values
reg=P.region.values
n=len(P)
K=pd.read_csv(OUT + "bleaching_agreement_k_regional.csv").set_index(["group","lead","held_out_year"]).k
kgrid=np.round(np.arange(0.01,1.0001,0.01),2)
p_clim=C.p_clim.values
k_clim=np.full(n,0.5)                                       #as 75 tune_k
for g in np.unique(reg):
	gi=reg==g
	for Y in np.unique(yr[gi]):
		tr=gi&(yr!=Y)
		if y[tr].sum()>0:
			fb=np.array([(p_clim[tr]>=kk).sum() for kk in kgrid])/y[tr].sum()
			k_clim[gi&(yr==Y)]=kgrid[np.argmin(np.abs(fb-1))]
yesC=p_clim>=k_clim
uy,yi=np.unique(yr,return_inverse=True)
pi=np.array([PROV.index(r) for r in reg])
def cube(v):
	return np.bincount(yi*len(PROV)+pi,weights=v.astype(float),minlength=len(uy)*len(PROV)).reshape(len(uy),len(PROV))
for l in [0]+list(leads):
	yesF=P["p_" + str(l)].values>=K.reindex(list(zip(reg,np.full(n,l),yr))).values
	r_,p_,d=analyse("Bleaching sedi_k",l,cube(yesF&y),cube(yesF&~y),cube(yesC&y),cube(yesC&~y),cube(y),cube(~y))
	rows+=r_
	prs+=p_
	D[("Bleaching sedi_k",l)]=pd.DataFrame(d,index=uy,columns=PROV)

R=pd.DataFrame(rows)
Q=pd.DataFrame(prs)
R.to_csv(OUT + "swap_independence_tests.csv",index=False)
Q.to_csv(OUT + "swap_independence_pairs.csv",index=False)
pd.set_option("display.width",250)
for dname in R.data.unique():
	X=R[R.data==dname]
	print("\n====",dname,"  diff by lead:",X[X.blocks=="year"].set_index("lead")["diff"].round(3).to_dict())
	print("p-value"); print(X.pivot(index="blocks",columns="lead",values="p_value").loc[list(GROUPINGS)].round(3).to_string())
	print("null 95th percentile"); print(X.pivot(index="blocks",columns="lead",values="null_q").loc[list(GROUPINGS)].round(3).to_string())
	print("cross-term share of the year-swap null variance between the blocks")
	print(X.pivot(index="blocks",columns="lead",values="cross_share").loc[["basin3","basin4","province"]].round(2).to_string())
	Y_=Q[Q.data==dname]
	ab=Y_.a.map(rlab).str[:14] + " | " + Y_.b.map(rlab).str[:14]
	print("pairwise uncentred correlation of swap effects over years (p from sign flips)")
	print(Y_.assign(pair=ab).pivot(index="pair",columns="lead",values="r").round(2).to_string())
	print(Y_.assign(pair=ab).pivot(index="pair",columns="lead",values="p_value").round(3).to_string())
#Largest year contributions at lead 3 (which years carry the advantage, per province)
for k in [k_ for k_ in [("DHW sedi_k",3),("Bleaching sedi_k",3)] if k_ in D]:
	d=D[k]
	print("\n",k,"largest swap effects (x1000) by year");print((d.loc[d.abs().sum(1).sort_values(ascending=False).index[:8]]*1000).round(1).to_string())
