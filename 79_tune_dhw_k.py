import numpy as np
import pandas as pd
import xarray as xr
import glob
from coracle_utils import *
from skillplots import yesno_metrics

#Tuned DHW rule for the "k" forecast product (user 2026-11-02, as 41 for bleaching): a location is exposed where the
#fraction of members with DHW >= threshold reaches k, with k (in steps of 1/25 member) tuned per forecast region (= impact
#region, data/pixel_map.csv) and lead month so that the frequency bias over the hindcast cell-months is closest to 1.
#Thresholds DHW >= 4 and >= 8; hindcast = members 0-24 (57's cell counts) vs observed CoralTemp DHW (22), target months to
#HINDCAST_END. k on all years (forecast rule, as 41 allyears) and leave-one-year-out (one k per held-out target year:
#the range of these is the product's k shading in 09, as for bleaching).
#Outputs (on the HPC, then copy to the same paths locally): model_outputs/dhw_k_regional_allyears.csv (group, threshold,
#lead, k, frequency bias / hit rate / false alarm ratio / SEDI on all years), model_outputs/dhw_k_regional.csv (group,
#threshold, lead, held_out_year, k). Usage: python 79_tune_dhw_k.py (HPC, after 57 for all years; 4 CPUs, ~10 min)

NM=25
O=xr.concat([xr.open_dataset(PIXEL_DIR + "obs_dhw_monthly_part" + str(p) + ".nc")[["obs"]] for p in range(1,9)],dim="coord_id")
ids=O.coord_id.values
PM=pd.read_csv("data/pixel_map.csv",usecols=["coord_id","region"]).drop_duplicates("coord_id").set_index("coord_id").region
#Forecast locations only: provinces of the forecast, cells with Coral/Algae (user 2026-12-06, coracle_utils.forecast_cells); cells counted equally
sel=forecast_cells(ids,PM.reindex(ids).values)
area=reef_weights(ids)
rnames,rcode=np.unique(np.where(sel,PM.reindex(ids).fillna("none").values.astype(str),"none"),return_inverse=True)
R_=len(rnames)
months=pd.DatetimeIndex(O.month.values).to_period("M")
years=np.arange(1985,HINDCAST_END.year+1)
Ny,nc=len(years),len(ids)
rows,lrows=[],[]
for t in [4,8]:
	ob=np.full((Ny,12,nc),-1,np.int8)
	for i,m in enumerate(months):
		if m.year in years and m<=HINDCAST_END:
			v=O.obs.isel(month=i).values
			ob[m.year-years[0],m.month-1]=np.where(np.isfinite(v),(v>=t).astype(np.int8),-1)
	#Histograms (lead, year, region, member count 0-25, obs)
	H=np.zeros((7,Ny,R_,NM+1,2),np.int64)
	HA=np.zeros((7,R_,NM+1,2))                                  #the same in reef area (check: area-weighted frequency bias)
	for f in sorted(glob.glob(OUT_DIR + "skill/cell_counts/cell_counts" + str(t) + "_*.npz")):
		z=np.load(f)
		assert (z["coord_id"]==ids).all()
		for init,c in zip(z["inits"],z["counts"]):
			init=pd.Period(init,"M")
			for l in range(7):
				tm=init+l
				if tm.year not in years or tm>HINDCAST_END:
					continue
				o=ob[tm.year-years[0],tm.month-1]
				ok=(c[l]!=255)&(o>=0)
				key=(rcode[ok].astype(np.int64)*(NM+1)+c[l][ok])*2+o[ok]
				H[l,tm.year-years[0]]+=np.bincount(key,minlength=R_*(NM+1)*2).reshape(R_,NM+1,2)
				HA[l]+=np.bincount(key,weights=area[ok],minlength=R_*(NM+1)*2).reshape(R_,NM+1,2)
	print("DHW >=",t,"histograms",flush=True)
	def tune(h):
		"""h (..., region, count, obs) -> member threshold m (1-25) per region with frequency bias closest to 1."""
		yes=np.flip(np.cumsum(np.flip(h.sum(-1),-1),-1),-1)[...,1:]          #cells with count >= m, m = 1..25
		bias=yes/np.maximum(h[...,1].sum(-1,keepdims=True),1)
		return np.argmin(np.abs(bias-1),-1)+1
	for l in range(7):
		tot=H[l].sum(0)
		m_all=tune(tot)
		m_loyo=tune(tot[None]-H[l])                                        #(year, region)
		for r,rn in enumerate(rnames):
			if rn=="none" or tot[r,:,1].sum()==0:
				continue
			m=m_all[r]
			pos,neg=tot[r,:,1],tot[r,:,0]
			s=yesno_metrics(pos[m:].sum(),pos[:m].sum(),neg[m:].sum(),neg[:m].sum())
			rows.append(dict(group=rn,threshold=t,lead=l+1,k=m/NM,n_events=int(pos.sum()),n_cellmonths=int(pos.sum()+neg.sum()),freq_bias_area=HA[l,r,m:].sum()/HA[l,r,:,1].sum(),
				**{k_:float(s[k_]) for k_ in ["freq_bias","hit_rate","false_alarm_ratio","sedi"]}))
			for yi in range(Ny):
				if H[l,yi,r].sum()>0:
					lrows.append(dict(group=rn,threshold=t,lead=l+1,held_out_year=int(years[yi]),k=m_loyo[yi,r]/NM))
A=pd.DataFrame(rows)
A.to_csv("model_outputs/dhw_k_regional_allyears.csv",index=False)
pd.DataFrame(lrows).to_csv("model_outputs/dhw_k_regional.csv",index=False)
pd.set_option("display.width",250)
print(A.pivot_table(index=["threshold","group"],columns="lead",values="k").round(2).to_string())
print(A.pivot_table(index=["threshold","group"],columns="lead",values="freq_bias").round(2).to_string())
print("Area-weighted frequency bias")
print(A.pivot_table(index=["threshold","group"],columns="lead",values="freq_bias_area").round(2).to_string())
