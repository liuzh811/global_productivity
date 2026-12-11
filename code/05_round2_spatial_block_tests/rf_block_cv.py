#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rf_block_cv.py -- spatial-block cross-validation of the random-forest downscaling of the
Chapman-Richards parameters (A_max, k, m), round-2 reviewer test.

Training table: sampled_predictors_hd.csv (the table used by the downscaling notebook
RC_A_rf_multiplemodel.ipynb): one row per calibration cell with fitted A, k, m and the
bioclimate / soil / remote-sensing predictors.

Cross-validation schemes (10 folds each unless stated):
  random      KFold, shuffled                   (the published skill was estimated this way)
  block10     10 x 10 degree lat-lon blocks, GroupKFold
  block20     20 x 20 degree blocks, GroupKFold
  continent   leave-one-continent-out
  biome_cont  leave-one-(ecozone group x continent)-out
Hyperparameters: a 12-model grid over the manuscript's ranges (n_trees 100/300/500,
variables per split 5/10, min leaf 1/6); 5 folds for the random and block schemes.  For each scheme: out-of-fold predictions of
every grid model, the 10 best models by random-CV R2 ensembled (mean), R2, RMSE and relative
RMSE per parameter.  Also: OOF error stratified by the number of field plots within the
cell's 3x3 degree window and by distance to the nearest field plot, and the ratio of the
block-CV RMSE to the per-pixel hyperparameter sigma (source E) of the published maps.

Outputs in round2/out/rf_block_cv/
"""
import os, sys, time, json, itertools
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold, GroupKFold
from sklearn.metrics import r2_score

ROOT = "/home/ubuntu/codes/secondforest_ms/round2"
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "out", "rf_block_cv")
os.makedirs(OUT, exist_ok=True)
TARGETS = ["fit_A", "fit_k", "fit_m"]
GRID = list(itertools.product([100, 300, 500], [5, 10], [1, 6]))
N_TOP = 5
SEED = 42
N_JOBS = 8

ZONE_OF_GEZ = {  # FAO GEZ -> climate zone (same grouping as the manuscript)
    "Boreal coniferous forest": "Boreal", "Boreal mountain system": "Boreal", "Boreal tundra woodland": "Boreal",
    "Temperate continental forest": "Temperate", "Temperate mountain system": "Temperate",
    "Temperate oceanic forest": "Temperate", "Temperate steppe": "Temperate", "Temperate desert": "Temperate",
    "Subtropical humid forest": "Subtropical", "Subtropical dry forest": "Subtropical",
    "Subtropical mountain system": "Subtropical", "Subtropical steppe": "Subtropical", "Subtropical desert": "Subtropical",
    "Tropical rainforest": "Tropical", "Tropical moist forest": "Tropical", "Tropical dry forest": "Tropical",
    "Tropical shrubland": "Tropical", "Tropical mountain system": "Tropical", "Tropical desert": "Tropical",
}


def load():
    df = pd.read_csv(os.path.join(DATA, "sampled_predictors_hd.csv"))
    df = df.dropna(subset=TARGETS)
    pred_cols = [c for c in df.columns if c not in TARGETS + ["Latitude", "Longitude"]]
    df = df.dropna(subset=pred_cols)
    df = df.reset_index(drop=True)
    # spatial groupings
    df["block10"] = (np.floor(df.Longitude / 10).astype(int) + 18) * 100 + (np.floor(df.Latitude / 10).astype(int) + 9)
    df["block20"] = (np.floor(df.Longitude / 20).astype(int) + 9) * 100 + (np.floor(df.Latitude / 20).astype(int) + 5)
    import geopandas as gpd
    pts = gpd.GeoDataFrame(df[["Longitude", "Latitude"]], geometry=gpd.points_from_xy(df.Longitude, df.Latitude), crs="EPSG:4326")
    cont = gpd.read_file(os.path.join(DATA, "continent", "continent.shp")).to_crs("EPSG:4326")
    ccol = [c for c in cont.columns if c.upper().startswith("CONTINENT")][0]
    j = gpd.sjoin_nearest(pts, cont[[ccol, "geometry"]], how="left")
    df["continent"] = j.groupby(level=0)[ccol].first().reindex(df.index).fillna("Unknown").values
    gez = gpd.read_file(os.path.join(DATA, "gez2010", "gez_2010_wgs84_simplified.shp")).to_crs("EPSG:4326")
    j2 = gpd.sjoin_nearest(pts, gez[["gez_name", "geometry"]], how="left")
    df["gez"] = j2.groupby(level=0)["gez_name"].first().reindex(df.index).fillna("Unknown").values
    df["zone"] = df.gez.map(ZONE_OF_GEZ).fillna("Other")
    df["biome_cont"] = df.zone + " | " + df.continent
    # field plots in the 3x3 degree window around each cell, and distance to nearest plot
    fld = pd.read_csv(os.path.join(DATA, "combined_field_data.csv"), usecols=["lon", "lat"]).dropna()
    fl = fld.lon.values; fa = fld.lat.values
    cnt = np.zeros(len(df), int); dmin = np.zeros(len(df))
    from scipy.spatial import cKDTree
    tree = cKDTree(np.c_[fl, fa])
    for i, (x, y) in enumerate(zip(df.Longitude.values, df.Latitude.values)):
        cnt[i] = tree.query_ball_point([x, y], r=1.5, p=np.inf, return_length=True)
        dmin[i] = tree.query([x, y])[0]
    df["n_field_3x3"] = cnt; df["dist_field_deg"] = dmin
    return df, pred_cols


def folds_for(df, scheme):
    if scheme == "random":
        return list(KFold(5, shuffle=True, random_state=SEED).split(df))
    if scheme in ("block10", "block20"):
        g = df[scheme].values
        return list(GroupKFold(5).split(df, groups=g))
    if scheme == "continent":
        g = df.continent.values
        return [(np.where(g != c)[0], np.where(g == c)[0]) for c in np.unique(g) if (g == c).sum() >= 20]
    if scheme == "biome_cont":
        g = df.biome_cont.values
        return [(np.where(g != c)[0], np.where(g == c)[0]) for c in np.unique(g) if (g == c).sum() >= 20]
    raise ValueError(scheme)


def oof_predictions(X, y, folds, params):
    nt, nv, nl = params
    oof = np.full(len(y), np.nan)
    for tr, te in folds:
        rf = RandomForestRegressor(n_estimators=nt, max_features=nv, min_samples_leaf=nl, random_state=SEED, n_jobs=N_JOBS)
        rf.fit(X[tr], y[tr]); oof[te] = rf.predict(X[te])
    return oof


def metrics(y, p):
    ok = np.isfinite(p)
    y = y[ok]; p = p[ok]
    rmse = float(np.sqrt(np.mean((p - y) ** 2)))
    return dict(n=int(ok.sum()), r2=float(r2_score(y, p)), rmse=rmse, rel_rmse_pct=100 * rmse / float(np.mean(y)),
                bias=float(np.mean(p - y)), rel_bias_pct=100 * float(np.mean(p - y)) / float(np.mean(y)))


def main():
    t0 = time.time()
    df, pred_cols = load()
    df.to_csv(os.path.join(OUT, "training_table_with_groups.csv"), index=False)
    print("rows", len(df), "predictors", len(pred_cols), "continents", df.continent.value_counts().to_dict(), flush=True)
    X = df[pred_cols].values.astype(np.float32)
    schemes = ["random", "block10", "block20", "continent", "biome_cont"]
    rows = []; oof_store = {}
    for tgt in TARGETS:
        y = df[tgt].values.astype(float)
        per_model = {}
        # full 27-model grid under random CV (the published selection rule), top models kept
        folds = folds_for(df, "random")
        for params in GRID:
            p = oof_predictions(X, y, folds, params)
            per_model[("random", params)] = p
            m = metrics(y, p); m.update(target=tgt, scheme="random", n_trees=params[0], max_features=params[1], min_leaf=params[2], kind="single")
            rows.append(m)
        rnd = sorted(GRID, key=lambda pr: -metrics(y, per_model[("random", pr)])["r2"])[:N_TOP]
        print(tgt, "random grid done; top models:", rnd, round(time.time() - t0), "s", flush=True)
        # the same top models under the spatial schemes
        for sch in schemes[1:]:
            folds = folds_for(df, sch)
            for params in rnd:
                p = oof_predictions(X, y, folds, params)
                per_model[(sch, params)] = p
                m = metrics(y, p); m.update(target=tgt, scheme=sch, n_trees=params[0], max_features=params[1], min_leaf=params[2], kind="single")
                rows.append(m)
            print(tgt, sch, "done", round(time.time() - t0), "s", flush=True)
        for sch in schemes:
            ens = np.nanmean(np.vstack([per_model[(sch, pr)] for pr in rnd]), axis=0)
            oof_store[(tgt, sch)] = ens
            m = metrics(y, ens); m.update(target=tgt, scheme=sch, n_trees=-1, max_features=-1, min_leaf=-1, kind=f"ensemble_top{N_TOP}")
            rows.append(m)
            df[f"oof_{tgt}_{sch}"] = ens
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "cv_metrics_all.csv"), index=False)
    # stratified skill of the ensemble: field plots present / absent, distance bins, zone, continent
    strat = []
    df["field_present"] = np.where(df.n_field_3x3 > 0, "plots in 3x3 window", "no plots in 3x3 window")
    df["dist_bin"] = pd.cut(df.dist_field_deg, [-0.01, 0.5, 1.5, 3, 6, 1000], labels=["<0.5", "0.5-1.5", "1.5-3", "3-6", ">6"])
    for tgt in TARGETS:
        y = df[tgt].values.astype(float)
        for sch in schemes:
            p = df[f"oof_{tgt}_{sch}"].values
            for col in ("field_present", "dist_bin", "zone", "continent"):
                for lev, sub in df.groupby(col, observed=True).groups.items():
                    ii = np.array(list(sub))
                    if ii.size < 20: continue
                    m = metrics(y[ii], p[ii]); m.update(target=tgt, scheme=sch, stratum_type=col, stratum=str(lev))
                    strat.append(m)
    pd.DataFrame(strat).to_csv(os.path.join(OUT, "cv_metrics_stratified.csv"), index=False)
    df.to_csv(os.path.join(OUT, "oof_predictions.csv"), index=False)
    # per-pixel hyperparameter sigma (source E) of the published maps, for the inflation ratio
    try:
        import rasterio
        CR = "/home/ubuntu/codes/CR_map_uncertainity"
        pairs = dict(fit_A=("a100_combined_to_gcs_treecover2000_v6_cog_crop_agg_1000m.tif", "a100_combined_to_gcs_treecover2000_uncertainty_Uint16_v6_cog_agg_1000m.tif", 0.1, 0.1),
                     fit_k=("k100_combined_to_gcs_treecover2000_v6_cog_crop_agg_1000m.tif", "k100_combined_to_gcs_treecover2000_uncertainty_Uint16_v6_cog_agg_1000m.tif", 1e-4, 1e-4),
                     fit_m=("m100_combined_to_gcs_treecover2000_v8_cog_crop_agg_1000m.tif", "m100_combined_to_gcs_treecover2000_uncertainty_Uint16_v8_cog_agg_1000m.tif", 1e-3, 1e-3))
        sig = {}
        for tgt, (fm, fs, sm, ss) in pairs.items():
            with rasterio.open(os.path.join(CR, fm)) as a, rasterio.open(os.path.join(CR, fs)) as b:
                st = 12
                mu = a.read(1, out_shape=(a.height // st, a.width // st)).astype(float) * sm
                sd = b.read(1, out_shape=(b.height // st, b.width // st)).astype(float) * ss
                ok = np.isfinite(mu) & np.isfinite(sd) & (mu > 0) & (sd > 0) & (mu < 1e4)
                rel = sd[ok] / mu[ok]
                sig[tgt] = dict(median_rel_sigma_E_pct=100 * float(np.median(rel)), mean_rel_sigma_E_pct=100 * float(np.mean(rel)),
                                rms_rel_sigma_E_pct=100 * float(np.sqrt(np.mean(rel ** 2))), n=int(ok.sum()))
        json.dump(sig, open(os.path.join(OUT, "sigma_E_relative.json"), "w"), indent=1)
        print("sigma_E", sig, flush=True)
    except Exception as e:
        print("sigma E sampling failed:", e, flush=True)
    print("done", round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main()
