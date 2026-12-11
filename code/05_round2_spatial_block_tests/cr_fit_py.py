#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cr_fit_py.py -- Python re-implementation of the 1-degree Chapman-Richards fit used in
results_uncertainty_A_D/cr_growth_uncertainty_A_D_v5_fast_serial.R, for the round-2
spatial-block test of uncertainty source D (field-plot sensitivity).

Replicates, step by step:
  * old-forest sample from the 2x2 deg window (cell bbox +/- 0.5) -> A = 95th percentile
  * remote-sensing age-biomass pairs from the 2x2 deg window (age 1-34, incl. savanna adds)
  * field plots from the 3x3 deg window (cell bbox +/- 1)
  * 3-yr age bins (cut breaks 1,4,...,298; right-open), per-bin 1.5*IQR filter, bin medians
  * fit k, m by Levenberg-Marquardt on bins with Age_mid <= 150 (A fixed), start (m=3, k=k_init)
  * growth metrics with carbon fraction 0.47; validity R2>0.5, 0<k<0.5, 0<m<10, not in bad_ids

Scenarios (uncertainty source D variants):
  baseline      all field plots (reference for the relative changes)
  D_random      20 x stratified random 75 % subsample of the plots, by age class (the paper's D)
  D_block1      leave-one-1-degree-block-out: the 3x3 window holds 9 blocks; each block that
                contains plots is removed in turn and the curve refitted
  D_nofield     all field plots removed (the curve relies on remote sensing + old forest only)

Usage (ctrees-dev env):
  python cr_fit_py.py cache                 # build the binned parquet cache (once)
  python cr_fit_py.py run baseline          # fit all valid cells
  python cr_fit_py.py run D_random
  python cr_fit_py.py run D_block1
  python cr_fit_py.py run D_nofield
  python cr_fit_py.py summarise             # relative changes, variance shares, tables
"""
import os, sys, time, json
import numpy as np
import pandas as pd
from multiprocessing import Pool

ROOT = "/home/ubuntu/codes/secondforest_ms/round2"
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "out", "D_block")
os.makedirs(OUT, exist_ok=True)
R_RESULTS = "/home/ubuntu/codes/results_uncertainty_A_D"

CARBON_FRACTION = 0.47
MAX_AGE = 300
FIT_AGE_MAX = 150
AGE_BIN = 3
A_QUANTILE = 0.95
N_BOOT_FIELD = 20
SEED = 20260520
VALID = dict(R2=0.5, k_min=0.0, k_max=0.5, m_min=0.0, m_max=10.0)

# --------------------------------------------------------------------------- data
def build_cache():
    t0 = time.time()
    rs = pd.read_csv(os.path.join(DATA, "rs_data_35_with_location.csv"),
                     usecols=["age", "biomass", "longitude", "latitude"], dtype=np.float64)
    rs_s = pd.read_csv(os.path.join(DATA, "rs_data_35_with_location_savannal.csv"),
                       usecols=["age", "biomass", "longitude", "latitude"], dtype=np.float64)
    rs = pd.concat([rs, rs_s], ignore_index=True)
    old = pd.read_csv(os.path.join(DATA, "old_forest_all_new_with_location.csv"),
                      usecols=["biomass", "longitude", "latitude"], dtype=np.float64)
    old_s = pd.read_csv(os.path.join(DATA, "old_forest_all_new_with_location_savannal2.csv"),
                        usecols=["biomass", "longitude", "latitude"], dtype=np.float64)
    old = pd.concat([old, old_s], ignore_index=True)
    fld = pd.read_csv(os.path.join(DATA, "combined_field_data.csv"),
                      usecols=["age", "biomass", "lon", "lat"]).rename(
        columns={"lon": "longitude", "lat": "latitude"}).astype(np.float64)
    for name, df in (("rs", rs), ("old", old), ("field", fld)):
        df = df[np.isfinite(df[["longitude", "latitude", "biomass"]]).all(axis=1)].copy()
        df["lon_bin"] = np.floor(df["longitude"]).astype(np.int16)
        df["lat_bin"] = np.floor(df["latitude"]).astype(np.int16)
        df.sort_values(["lon_bin", "lat_bin"], inplace=True)
        df.reset_index(drop=True, inplace=True)
        df.to_parquet(os.path.join(DATA, f"cache_{name}.parquet"))
        print(name, len(df), "rows", round(time.time() - t0), "s", flush=True)


class Table:
    """binned point table with fast window queries"""
    def __init__(self, name):
        df = pd.read_parquet(os.path.join(DATA, f"cache_{name}.parquet"))
        self.lon = df["longitude"].values; self.lat = df["latitude"].values
        self.bio = df["biomass"].values
        self.age = df["age"].values if "age" in df else None
        key = (df["lon_bin"].values.astype(np.int64) + 180) * 1000 + (df["lat_bin"].values.astype(np.int64) + 90)
        uk, start, cnt = np.unique(key, return_index=True, return_counts=True)
        self.idx = {int(k): (int(s), int(s + c)) for k, s, c in zip(uk, start, cnt)}

    def window(self, xmin, xmax, ymin, ymax):
        sel = []
        for lb in range(int(np.floor(xmin)), int(np.floor(xmax)) + 1):
            for tb in range(int(np.floor(ymin)), int(np.floor(ymax)) + 1):
                r = self.idx.get((lb + 180) * 1000 + (tb + 90))
                if r: sel.append(np.arange(r[0], r[1]))
        if not sel: return np.zeros(0, dtype=np.int64)
        ii = np.concatenate(sel)
        lon = self.lon[ii]; lat = self.lat[ii]
        ok = (lon >= xmin) & (lon <= xmax) & (lat >= ymin) & (lat <= ymax)
        return ii[ok]


TABLES = {}
GRID = None


def load_all():
    global GRID
    for n in ("rs", "old", "field"):
        TABLES[n] = Table(n)
    import geopandas as gpd
    g = gpd.read_file(os.path.join(DATA, "1d_grid", "grid_world_1.shp"))
    b = g.bounds
    GRID = pd.DataFrame(dict(id=g["id"].astype(int).values, xmin=b.minx.values, xmax=b.maxx.values,
                             ymin=b.miny.values, ymax=b.maxy.values)).set_index("id")


# --------------------------------------------------------------------------- fitting
def cr_agb(t, A, k, m):
    return A * (1.0 - np.exp(-k * t)) ** m


def growth_metrics(A, k, m):
    t = np.arange(0, MAX_AGE + 1, dtype=float)
    with np.errstate(invalid="ignore"):
        agc = CARBON_FRACTION * cr_agb(t, A, k, m)
    d = np.diff(agc)
    return dict(AGC_20=agc[20], AGC_100=agc[100], AGC_200=agc[200], AGC_300=agc[300],
                G_0_20=(agc[20] - agc[0]) / 20, G_20_100=(agc[100] - agc[20]) / 80,
                G_100_200=(agc[200] - agc[100]) / 100, G_100_300=(agc[300] - agc[100]) / 200,
                G_peak=np.nanmax(d), Age_peak=int(np.nanargmax(d)))


def age_bin_summary(age, bio):
    """replicates prepare_age_bin_summary(): returns (Age_mid, Median_agb, n) arrays"""
    ok = np.isfinite(age) & np.isfinite(bio) & (bio > 0)
    age = age[ok].astype(float); bio = bio[ok].astype(float)
    # cut(age, breaks = seq(1, 300, 3), include.lowest = TRUE, right = FALSE)
    inb = (age >= 1) & (age <= 298)
    age = age[inb]; bio = bio[inb]
    if age.size == 0: return np.zeros(0), np.zeros(0), np.zeros(0, int)
    j = np.minimum(np.floor((age - 1) / AGE_BIN).astype(int), 98)
    mids = AGE_BIN * j + 2
    out_mid, out_med, out_n = [], [], []
    for mid in np.unique(mids):
        b = bio[mids == mid]
        q1, q3 = np.percentile(b, [25, 75]); iqr = q3 - q1
        keep = (b > q1 - 1.5 * iqr) & (b < q3 + 1.5 * iqr)
        b = b[keep]
        if b.size == 0: continue
        out_mid.append(mid); out_med.append(np.median(b)); out_n.append(b.size)
    return np.array(out_mid, float), np.array(out_med, float), np.array(out_n, int)


def fit_km(A, t, y):
    from scipy.optimize import least_squares
    rng = (y.max() - y.min()) / (t.max() - t.min()) if t.max() > t.min() else np.nan
    k_init = t.max() / rng if (np.isfinite(rng) and rng != 0) else np.nan
    if not (np.isfinite(k_init) and 0 < k_init <= 1): k_init = 0.03
    best = None
    for m0, k0 in ((3.0, k_init), (3.0, 0.03)):
        def resid(p):
            m, k = p
            with np.errstate(invalid="ignore", over="ignore"):
                r = y - A * (1.0 - np.exp(-k * t)) ** m
            return np.where(np.isfinite(r), r, 1e6)
        try:
            sol = least_squares(resid, x0=[m0, k0], method="lm", max_nfev=4000, xtol=1e-10, ftol=1e-10)
            if sol.success or sol.status > 0:
                best = sol; break
        except Exception:
            continue
    if best is None: return None
    m, k = best.x
    rss = float(np.sum(best.fun ** 2)); tss = float(np.sum((y - y.mean()) ** 2))
    return k, m, 1 - rss / tss if tss > 0 else np.nan


def fit_one(cell_id, field_idx_keep=None, scenario="baseline", source="baseline", rng=None):
    """field_idx_keep: boolean mask over the cell's 3x3-window field plots (None = all)"""
    g = GRID.loc[cell_id]
    x0, x1, y0, y1 = g.xmin, g.xmax, g.ymin, g.ymax
    old = TABLES["old"]; rs = TABLES["rs"]; fld = TABLES["field"]
    io = old.window(x0 - 0.5, x1 + 0.5, y0 - 0.5, y1 + 0.5)
    ob = old.bio[io]; ob = ob[np.isfinite(ob) & (ob > 0)]
    ir = rs.window(x0 - 0.5, x1 + 0.5, y0 - 0.5, y1 + 0.5)
    ra = np.maximum(1.0, rs.age[ir].astype(float)); rb = rs.bio[ir].astype(float)
    okr = np.isfinite(ra) & np.isfinite(rb) & (rb > 0); ra = ra[okr]; rb = rb[okr]
    jf = fld.window(x0 - 1, x1 + 1, y0 - 1, y1 + 1)
    fa = fld.age[jf].astype(float); fb = fld.bio[jf].astype(float)
    if field_idx_keep is not None:
        fa = fa[field_idx_keep]; fb = fb[field_idx_keep]
    okf = np.isfinite(fa) & np.isfinite(fb) & (fb > 0); fa = fa[okf]; fb = fb[okf]
    rec = dict(id=cell_id, scenario=scenario, uncertainty_source=source, status="failed", fail_reason=None,
               fit_A=np.nan, fit_k=np.nan, fit_m=np.nan, R_square=np.nan,
               n_rs=int(ra.size), n_field=int(fa.size), n_old=int(ob.size), n_age_bins=0)
    if ob.size <= 10:
        rec["fail_reason"] = "too_few_old_forest_points"; return rec
    mid, med, n = age_bin_summary(np.concatenate([ra, fa]), np.concatenate([rb, fb]))
    if mid.size <= 4:
        rec["fail_reason"] = "too_few_age_bins_after_filtering"; return rec
    sel = mid <= FIT_AGE_MAX
    if sel.sum() <= 4:
        rec["fail_reason"] = "too_few_fit_age_bins_le_fit_age_max"; return rec
    A = float(np.percentile(ob, 100 * A_QUANTILE))
    if not (np.isfinite(A) and A > 0):
        rec["fail_reason"] = "invalid_A_value"; return rec
    r = fit_km(A, mid[sel], med[sel])
    if r is None:
        rec["fail_reason"] = "lm_failed"; return rec
    k, m, r2 = r
    rec.update(status="success", fit_A=A, fit_k=k, fit_m=m, R_square=r2, n_age_bins=int(sel.sum()))
    with np.errstate(invalid="ignore", over="ignore"):
        rec.update(growth_metrics(A, k, m))
    return rec


def field_window_info(cell_id):
    """indices, ages, 1-degree block labels of the field plots in the cell's 3x3 window"""
    g = GRID.loc[cell_id]; fld = TABLES["field"]
    jf = fld.window(g.xmin - 1, g.xmax + 1, g.ymin - 1, g.ymax + 1)
    age = fld.age[jf].astype(float)
    blk = (np.floor(fld.lon[jf]) - np.floor(g.xmin)).astype(int) + 1, (np.floor(fld.lat[jf]) - np.floor(g.ymin)).astype(int) + 1
    block = np.clip(blk[0], 0, 2) * 3 + np.clip(blk[1], 0, 2)   # 0..8
    return jf, age, block


def age_class(age):
    return np.where(age <= 20, 0, np.where(age <= 100, 1, 2))


def run_cell(args):
    cell_id, scen = args
    out = []
    if scen == "baseline":
        out.append(fit_one(cell_id))
    elif scen == "D_nofield":
        jf, age, block = field_window_info(cell_id)
        keep = np.zeros(jf.size, bool)
        out.append(fit_one(cell_id, keep, "nofield", "D_nofield"))
    elif scen == "D_random":
        jf, age, block = field_window_info(cell_id)
        ac = age_class(age)
        for b in range(1, N_BOOT_FIELD + 1):
            rng = np.random.default_rng(SEED + 500000 + b * 1000 + int(cell_id))
            keep = np.zeros(jf.size, bool)
            for c in np.unique(ac):
                ii = np.where(ac == c)[0]
                n_take = max(1, int(np.floor(ii.size * 0.75)))
                keep[rng.choice(ii, n_take, replace=False)] = True
            out.append(fit_one(cell_id, keep, f"field_subsample_{b:03d}", "D_random"))
    elif scen == "D_block1":
        jf, age, block = field_window_info(cell_id)
        for bl in np.unique(block):
            keep = block != bl
            out.append(fit_one(cell_id, keep, f"drop_block_{bl}", "D_block1"))
    return out


def valid_mask(df, bad_ids):
    return ((df.status == "success") & np.isfinite(df.R_square) & (df.R_square > VALID["R2"]) &
            np.isfinite(df.fit_A) & (df.fit_A > 0) & (df.fit_k > VALID["k_min"]) & (df.fit_k < VALID["k_max"]) &
            (df.fit_m > VALID["m_min"]) & (df.fit_m < VALID["m_max"]) & ~df.id.isin(bad_ids))


def run(scen, n_proc=8):
    load_all()
    base = pd.read_csv(os.path.join(R_RESULTS, "baseline_curve_param_valid.csv"), usecols=["id", "n_field"])
    ids = base.id.astype(int).tolist()
    if scen != "baseline":
        ids = base.loc[base.n_field > 0, "id"].astype(int).tolist()   # D only acts where plots exist
    print(scen, "cells:", len(ids), flush=True)
    t0 = time.time()
    with Pool(n_proc) as p:
        res = []
        for i, r in enumerate(p.imap_unordered(run_cell, [(c, scen) for c in ids], chunksize=8)):
            res.extend(r)
            if i % 500 == 0: print(i, round(time.time() - t0), "s", flush=True)
    df = pd.DataFrame(res)
    df.to_csv(os.path.join(OUT, f"{scen}_all.csv"), index=False)
    print("done", scen, len(df), "rows", round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "cache": build_cache()
    elif cmd == "run": run(sys.argv[2])
