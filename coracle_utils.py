import numpy as np
import pandas as pd
import xarray as xr
import os

#Shared paths
CORACLE_DIR="/home/bsc/bsc400019/Coracle/"
FORECAST_DIR="/esarchive/Coracle/forecast_sst/"
OUT_DIR="/esarchive/Coracle/forecast_attr/"
PIXEL_DIR=OUT_DIR + "pixels/"
HOTSPOT_OBS_DIR="/esarchive/obs/noaa/coraltemp/daily/hotspot/"
CORALTEMP_DAILY_DIR="/esarchive/Coracle/climate_data/coraltemp_hs/original/"
SLOPES_FILE="/esarchive/Coracle/GMT_attr_stats/slopes.nc"
SLOPES_BOOT_FILE=OUT_DIR + "slopes_boot_N100_seed0.nc"

#Hindcast / forecast split (design decision): the 2026/27 El Nino starts in May 2026. All hindcast verification uses
#target months up to HINDCAST_END only; forecasts are initialized from 2026-05 onwards
HINDCAST_END=pd.Period("2026-04","M")
#Latest forecast initialization (update when a new one arrives) and all initializations of the 2026/27 El Nino forecast
LATEST_INIT="2026-11"
NINO_INITS=[str(p) for p in pd.period_range("2026-05",LATEST_INIT,freq="M")]
#Coral reef provinces of the forecast products and their validation (user 2026-11-03: one consistent product with skill for
#both DHW and bleaching): all provinces with a bleaching model whose hindcast skill supports it. Red Sea & Arabia (bleaching
#model predicts ~0), Central Pacific (bleaching skill no better than the climatology at seasonal leads) and the
#Tropical Eastern Pacific (no bleaching model) are dropped from the DHW forecasts too, so DHW and bleaching share one set of
#locations. Names = region column of data/pixel_map.csv / data/location_regions.csv.
FORECAST_PROVINCES=["Caribbean","GBR","NW_Pacific","Coral_Triangle","Western_Indian_Ocean"]
#Severe bleaching (>= 30%) is only forecast and validated where the province's impact model reaches it (user 2026-12-06): the NW Pacific model levels
#off at ~25% heat-driven bleaching, so it stays in the DHW and bleaching >= 10% products only. "Global" percentages of every product,
#severe bleaching included, are of the reef area of ALL FORECAST_PROVINCES (NW Pacific counted as not severely bleached).
SEVERE_PROVINCES=[r for r in FORECAST_PROVINCES if r!="NW_Pacific"]
def provinces_for(var,thr):
	"""Coral reef provinces of the forecast / validation of a variable ("DHW" or "Bleaching") and threshold."""
	return SEVERE_PROVINCES if var=="Bleaching" and thr>=30 else FORECAST_PROVINCES
#Aggregation weights (user 2026-11-26, as the Coracle attribution, ../Coracle 1_reef_locations_sst/09_reef_area_aca.py): every
#"% of locations" of the forecast products (19, 20, 83, 89, 90, 93, 99) is a % of coral reef AREA = Allen Coral Atlas benthic class
#Coral/Algae area (km2) in the location's ~5 km footprint (data/reef_area_locations.csv, copied from ../Coracle/data/; locations
#without mapped Coral/Algae get weight 0). Env FORECAST_WEIGHT=cells restores the earlier unweighted location counts. The hindcast
#validation stays cell by cell (each cell is one forecast).
WEIGHTING=os.environ.get("FORECAST_WEIGHT","area")
assert WEIGHTING in ("area","cells"),WEIGHTING
_REEF_AREA=None
def reef_weights(coord_id):
	"""Aggregation weight per location (array of coord_id): Coral/Algae area in km2, or 1 with FORECAST_WEIGHT=cells."""
	global _REEF_AREA
	coord_id=np.asarray(coord_id)
	if WEIGHTING=="cells":
		return np.ones(len(coord_id))
	if _REEF_AREA is None:
		_REEF_AREA=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),"data","reef_area_locations.csv")).set_index("coord_id").reef_area_km2
	return _REEF_AREA.reindex(coord_id).fillna(0).values.astype(float)
def forecast_cells(coord_id,region):
	"""Forecast locations (user 2026-12-06): reef locations of the forecast provinces with mapped Coral/Algae (Allen Coral Atlas benthic area > 0; 44,022 of
	the 58,587 reef-extent locations). Used by every forecast product, map and DHW validation; the bleaching validation keeps all surveys."""
	A=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),"data","reef_area_locations.csv")).set_index("coord_id").reef_area_km2
	return np.isin(np.asarray(region,dtype=object).astype(str),FORECAST_PROVINCES)&(A.reindex(np.asarray(coord_id)).fillna(0).values>0)
def hindcast_only(df,col="target"):
	"""Rows whose target month is up to HINDCAST_END."""
	return df[pd.DatetimeIndex(df[col]).to_period("M")<=HINDCAST_END]

#Past-only ("no future data") validation (user 2026-11-18): Andreas's expanding-window bias adjustments, one folder per fitting
#period fit_2002-<end> with forecast DHW for EVERY initialization 1985-2026 (same format and method as dhw/). A start year Y0 uses
#fit_2002-(Y0-1) for all its forecasts (frozen rule, user 2026-11-18), training (k, impact models, climatology) on years < Y0.
#PAST_ONLY_TEST: which forecasts count as out of sample for Y0. "target" (Andreas 2026-11-18: fit 2002-2016 uses the CoralTemp
#observations of 2002-2016, then bias-adjusts every year): every target month from Y0-01 at every lead (a forecast initialised in
#Y0 - 1 for a target in Y0 was adjusted without that target's observations). "init" (stricter, used before his answer): only
#forecasts initialised from Y0-01, so at lead l the test window starts at target month Y0-01 + (l - 1).
EXPANDING_DIR=FORECAST_DIR + "expanding_window/dhw/"
PAST_ONLY_TEST="target"
def expanding_fits():
	"""End years of the available expanding-window fits (fit_2002-<end>), sorted."""
	if not os.path.isdir(EXPANDING_DIR):
		return []
	return sorted(int(f.split("-")[1]) for f in os.listdir(EXPANDING_DIR) if f.startswith("fit_2002-"))
#Leave-5-years-out bias adjustment (Andreas 2026-11-20, user: second, fully independent hindcast test next to the rolling past-only one):
#every initialization year's hindcast from a bias adjustment fitted on the full reference period minus the 5 years centred on that
#year; inits 1985-01 to 2025-12, same format as dhw/. Combined with the leave-one-year-out impact models, k and climatology.
L5YO_DIR=FORECAST_DIR + "leave_5_years_out/dhw/"
def dhw_dir(fit=None):
	"""Forecast DHW folder (containing initialization=YYYY-MM/): the main product, the leave-5-years-out product ("l5yo") or the
	expanding-window fit ending in <fit>."""
	if fit in (None,"main"):
		return FORECAST_DIR + "dhw/"
	if fit=="l5yo":
		return L5YO_DIR
	return EXPANDING_DIR + "fit_2002-" + str(fit) + "/"
def fit_arg(argv):
	"""DHW product from a "fit=<end year>|l5yo" argument (None = main product)."""
	a=next((x for x in argv if x.startswith("fit=")),None)
	if a is None or a[4:]=="main":
		return None
	return "l5yo" if a[4:]=="l5yo" else int(a[4:])
def skill_sub(fit=None):
	"""Subfolder of OUT_DIR/skill/ (and data/skill/) for a DHW product: "" (main), "l5yo/", "expanding/fit_2002-<end>/"."""
	if fit in (None,"main"):
		return ""
	return "l5yo/" if fit=="l5yo" else "expanding/fit_2002-" + str(fit) + "/"
def product_arg(argv):
	"""Hindcast DHW product of the validation scripts from a bare "l5yo" argument: ("l5yo", "l5yo/") or (None, "") for the main
	(static) bias adjustment; the subfolder goes between the spec and the threshold folder (model_outputs/<spec>/l5yo/t30/)."""
	return ("l5yo","l5yo/") if "l5yo" in argv or "fit=l5yo" in argv else (None,"")

#Number of realisations combining independent uncertainty sources (ensemble member, GMT-slope
#bootstrap sample, impact-model coefficient draw), instead of fully crossing them
N_REAL=1000

def realisation_map(nmember,nsample,seed=42):
	"""Member index (cycling, so each member is used equally often) and slope-sample index
	(each sample used equally often, randomly paired with members) for each realisation."""
	member_idx=np.arange(N_REAL)%nmember
	sample_idx=np.random.default_rng(seed).permutation(np.resize(np.arange(nsample),N_REAL))
	return member_idx,sample_idx

#Location sets: "sites" (Coracle bleaching sites, data/sites_map.csv) or "pixels<k>" (all forecast
#locations in parquet part k, data/pixel_map.csv, Site_ID = coord_id)
def load_locations(locset):
	"""Location table, bootstrap-slope file and central-slope file for a location set."""
	if locset=="sites":
		L=pd.read_csv("data/sites_map.csv")
		return L.loc[L.use].reset_index(drop=True),SLOPES_BOOT_FILE,SLOPES_FILE
	part=int(locset.replace("pixels",""))
	L=pd.read_csv("data/pixel_map.csv")
	return (L.loc[L.part==part].reset_index(drop=True),
		PIXEL_DIR + "slopes_boot_N100_seed0_part" + str(part) + ".nc",PIXEL_DIR + "slopes_central_part" + str(part) + ".nc")

def load_slopes(locset):
	"""GMT-regression slopes (sample, dayofyear, Site_ID): bootstrap samples if available, else central."""
	L,boot,central=load_locations(locset)
	if os.path.exists(boot):
		s=xr.open_dataarray(boot).load()
	else:
		s=xr.open_dataarray(central) if locset!="sites" else xr.open_dataset(central).slope
		s=s.expand_dims(sample=[0]).load()
		boot=central
	if "coord_id" in s.dims:
		s=s.rename(coord_id="Site_ID")
	return s,boot

#CoralTemp 0.05 deg grid (latitude descending): indices of cell centres
CT_LAT0=89.975
CT_LON0=-179.975
def ct_index(lat,lon):
	return np.rint((CT_LAT0-np.asarray(lat))/0.05).astype(int),np.rint((np.asarray(lon)-CT_LON0)/0.05).astype(int)%7200

#Coracle bleaching sites (as in Coracle 07_counterfactual_DHWs_source.py)
def load_coracle_sites():
	DF_bleach=pd.read_csv(CORACLE_DIR + "bleaching_data_final/Final_Combined_Data_all_levels_01July2026.csv")
	DF_bleach.loc[DF_bleach.Source=="Mermaid","Bleaching_Level"]="Population"
	DF_bleach=DF_bleach.loc[DF_bleach.Bleaching_Level=="Population"]
	return DF_bleach[["Site_ID","Latitude_Degrees","Longitude_Degrees","Ecoregion_Name","Realm_Name","Country_Name"]].groupby("Site_ID").first().reset_index()

#ERA5 GMT smoothed with 9 year rolling mean, reflecting boundary conditions (Coracle 07)
def smooth_GMT(GMT):
	return xr.concat((GMT,GMT[::-1]),dim="year").rolling(year=9,center=True).mean()[:GMT.shape[0]]

#Coral Reef Watch DHW from daily hotspots (Coracle 04/07): hotspots >1 summed over 84 days / 7
def calc_DHW(hotspot,dim="time"):
	DHW=hotspot.where(hotspot>1,0)
	return DHW.rolling({dim:84}).sum()/7

#Rapid OLS across multiple dimensions with LinAlg vectorisation (Coracle 07)
def lin_reg_2D(X,Y):
        # Add intercept column
        X_mat = np.column_stack([np.ones(len(X)), X])  # shape (n_samples, 2)

        # Solve regression
        beta, residuals, rank, s = np.linalg.lstsq(X_mat, Y, rcond=None)
        # beta shape: (2, n_targets)
        intercept = beta[0, :]  # first row = intercepts
        slope = beta[1, :]      # second row = slopes

        # Predicted values and residuals
        Y_hat = X_mat @ beta
        resids = Y - Y_hat

        # Explained variance (R^2)
        SS_tot = ((Y - Y.mean(axis=0))**2).sum(axis=0)
        SS_res = ((Y - Y_hat)**2).sum(axis=0)
        R2 = 1 - SS_res / SS_tot
        return(R2,intercept,slope,resids)

#block bootstrap resample with block of width W, preserving structure (spatial) along the first dimensions (Coracle 07)
def block_resample(X,W):
        n = X.shape[-1]
        n_blocks = int(np.ceil(n / W))
        starts = np.random.randint(0, n - W + 1, size=n_blocks)
        blocks = [X[...,s:s + W] for s in starts]
        resampled = np.concatenate(blocks,axis=-1)
        return resampled[...,:n]

#Nearest non-NaN grid cell to (lat, lon), expanding search window (Coracle 08_additional_DHW_variables.py)
def sel_nearest_valid(da, lat, lon, lat_dim="lat", lon_dim="lon", max_search_radius=10):
    lats = da[lat_dim].values
    lons = da[lon_dim].values

    lat_idx = np.argmin(np.abs(lats - lat))
    lon_idx = np.argmin(np.abs(lons - lon))

    def is_valid(la_i, lo_i):
        cell = da.isel({lat_dim: la_i, lon_dim: lo_i})
        return bool(np.any(np.isfinite(cell.values)))

    if is_valid(lat_idx, lon_idx):
        return da.isel({lat_dim: lat_idx, lon_dim: lon_idx})

    for radius in range(1, max_search_radius + 1):
        lat_slice = slice(max(0, lat_idx - radius), min(len(lats), lat_idx + radius + 1))
        lon_slice = slice(max(0, lon_idx - radius), min(len(lons), lon_idx + radius + 1))

        candidates = da.isel({lat_dim: lat_slice, lon_dim: lon_slice})

        valid_mask = np.any(np.isfinite(candidates.values),
                            axis=tuple(range(2, candidates.ndim)))

        if not np.any(valid_mask):
            continue

        cand_lats = candidates[lat_dim].values
        cand_lons = candidates[lon_dim].values
        lat_grid, lon_grid = np.meshgrid(cand_lats, cand_lons, indexing="ij")

        dist = np.sqrt((lat_grid - lat) ** 2 + (lon_grid - lon) ** 2)
        dist[~valid_mask] = np.inf

        best = np.unravel_index(np.argmin(dist), dist.shape)
        return candidates.isel({lat_dim: best[0], lon_dim: best[1]})

    raise ValueError(
        f"No valid (non-NaN) grid cell found within {max_search_radius} cells of "
        f"lat={lat}, lon={lon}."
    )
