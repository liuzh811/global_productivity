#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
resum_engine_blockcv.py -- copy of resum_engine.py with an optional per-parameter error floor from the
spatial-block cross-validation (env RESUM_BLOCK_REL). Round-2 sensitivity run only.

resum_engine.py -- single uncertainty engine for the secondary-forest revision.

Replaces, with ONE convention, the three embedded scripts of
20250909_plot_paper_figure_copy.ipynb (cells 142 stocks, 214 flux, 183 decomposition):

  * mask      : forest pixels (cover >= 20 %) with finite A, k, m, age.  Missing sigma
                rasters are treated as sigma = 0 (NOT filled) -- same as the stock script.
  * sensitivity: central +/- 1 sigma differences  S_x = [q(x+s) - q(x-s)] / 2
                for x in {A, k, m, age} (secant, not tangent) -- same as the stock script.
  * inflation : optional 1/sqrt(I_E) factor on the A, k, m sensitivities per age class so
                the parameter term represents sources A-E of the Fig S6 decomposition.
  * aggregation rules: quadrature (independent pixels), cell_corr (1 deg cells),
                full_corr (one global bias per source = the paper's source-coherent rule),
                full_abs (no sign cancellation).  Sources always combined in quadrature.
  * reporting : 1 sigma (sd) and 90 % CI (1.645 sd) side by side.

Quantities: flux_2020, current_stock, stock_2050, stock_2100, stock_max,
            unrealized_max, unrealized_2050, unrealized_2100   (PgC; flux PgC/yr)

Outputs (OUT_DIR = tmp_resum_uncertainty/<tag>/):
  summary.csv, summary.json                 totals, sigma per source and rule, shares
  by_age_class.csv                          per age class (full_corr + cell_corr)
  by_zone_ageclass.csv, by_zone.csv         climate zone x age class, all quantities
  flux_by_ecoregion_continent_ageclass.csv  same columns as the old flux CSV (donut, IPCC)
  flux_by_latitude_ageclass.csv             same columns as the old latitude CSV
  variance_decomp_by_{biome,zone,latitude}_ageclass.csv   cell-183 format (metric = current/unrealized/flux)
  age_localization.csv, age_localization.npz   where the age term lives (|c| and c^2 rules)
  cells_<q>.csv                             per-1deg-cell signed sums
  rasters/<q>_mean.tif, rasters/<q>_sd.tif  per-pixel mean and 1-sigma sd (flux, current, unrealized_max)

Usage (ctrees-dev env, from ~/codes):
  python resum_engine.py E_only
  python resum_engine.py A_to_E tmp_resum_uncertainty/inflation_by_ageclass.csv
"""
import os, sys, csv, json, time
BLOCK_REL = json.loads(os.environ.get("RESUM_BLOCK_REL", "{}"))   # {"A": rel RMSE, "k": ..., "m": ...} from spatial-block CV
import numpy as np
import rasterio
from rasterio import features
from rasterio.windows import Window, transform as wtransform

# ============================ CONFIG ============================
CR_DIR = "CR_map_uncertainity"
A_MEAN = os.path.join(CR_DIR, "a100_combined_to_gcs_treecover2000_v6_cog_crop_agg_1000m.tif")
K_MEAN = os.path.join(CR_DIR, "k100_combined_to_gcs_treecover2000_v6_cog_crop_agg_1000m.tif")
M_MEAN = os.path.join(CR_DIR, "m100_combined_to_gcs_treecover2000_v8_cog_crop_agg_1000m.tif")
A_SIG = os.path.join(CR_DIR, "a100_combined_to_gcs_treecover2000_uncertainty_Uint16_v6_cog_agg_1000m.tif")
K_SIG = os.path.join(CR_DIR, "k100_combined_to_gcs_treecover2000_uncertainty_Uint16_v6_cog_agg_1000m.tif")
M_SIG = os.path.join(CR_DIR, "m100_combined_to_gcs_treecover2000_uncertainty_Uint16_v8_cog_agg_1000m.tif")
AGE_MEAN = os.path.join(CR_DIR, "median_forest_age_2020_Besnard_reprojected.tif")
AGE_SIG = os.path.join(CR_DIR, "std_forest_age_2020_Besnard_reprojected.tif")
A_SCL, K_SCL, M_SCL = 1 / 10.0, 1 / 10000.0, 1 / 1000.0
PIXEL_AREA = "/vsis3/forest-productivity-do-not-delete/vector-data/da_area_ha_1km.tif"
FOREST_COVER = "/vsis3/forest-productivity-do-not-delete/input-data/forest_cover/forest_cover_2020.tif"
ECO_SHP = "forest-productivity-do-not-delete/vector-data/CompareWithSusan/gez2010/gez_2010_wgs84_simplified.shp"
ECO_COL = "gez_name"
CONT_SHP = "forest-productivity-do-not-delete/vector-data/continent/continent.shp"
CONT_COL = "CONTINENT"

CF = 0.5
CI_Z = 1.645
TC_THD = 20.0
A_FLOOR, K_FLOOR, M_FLOOR = 10.0, 0.0025, 0.5
AGE_EDGES = [20, 50, 100]
AGE_LABELS = ["0-20", "21-50", "51-100", ">100"]
NC = len(AGE_LABELS)
BLOCK_ROWS = 256
NODATA = -9999.0
NB = 180                      # 1-deg latitude bands
NCELL = 180 * 360             # 1-deg cells
FINE_AGE_MAX = 300            # 1-yr age bins for the localization curve

Q = ["flux_2020", "current_stock", "stock_2050", "stock_2100", "stock_max",
     "unrealized_max", "unrealized_2050", "unrealized_2100"]
RASTER_Q = ["flux_2020", "current_stock", "unrealized_max"]
SRC = ["A", "k", "m", "age"]
RULES = ["quadrature", "cell_corr", "full_corr", "full_abs"]

SELECTED_ECO = [
    "Boreal coniferous forest", "Boreal mountain system", "Boreal tundra woodland",
    "Subtropical dry forest", "Subtropical humid forest", "Subtropical mountain system",
    "Temperate continental forest", "Temperate mountain system", "Temperate oceanic forest",
    "Tropical dry forest", "Tropical moist forest", "Tropical mountain system", "Tropical rainforest"]
ZONES = ["Boreal", "Temperate", "Subtropical", "Tropical"]
ZONE_OF = {e: e.split()[0] for e in SELECTED_ECO}
GEZ_ABBR = {
    "Boreal coniferous forest": "Bor.con.", "Boreal mountain system": "Bor.mt.",
    "Boreal tundra woodland": "Bor.tun.", "Temperate continental forest": "Temp.cont.",
    "Temperate mountain system": "Temp.mt.", "Temperate oceanic forest": "Temp.oce.",
    "Subtropical dry forest": "Strop.dry", "Subtropical humid forest": "Strop.hum.",
    "Subtropical mountain system": "Strop.mt.", "Tropical dry forest": "Trop.dry",
    "Tropical moist forest": "Trop.moist", "Tropical mountain system": "Trop.mt.",
    "Tropical rainforest": "Trop.rain."}
# ================================================================


def S_fn(age, k, m):
    return (1.0 - np.exp(-k * np.maximum(age, 0.0))) ** m


def quantities(A, k, m, age):
    cur = CF * A * S_fn(age, k, m)
    c50 = CF * A * S_fn(age + 30.0, k, m)
    c100 = CF * A * S_fn(age + 70.0, k, m)
    cmax = CF * A
    return {"flux_2020": cur - CF * A * S_fn(age - 1.0, k, m),
            "current_stock": cur, "stock_2050": c50, "stock_2100": c100, "stock_max": cmax,
            "unrealized_max": np.maximum(cmax - cur, 0.0),
            "unrealized_2050": np.maximum(c50 - cur, 0.0),
            "unrealized_2100": np.maximum(c100 - cur, 0.0)}


def read_block(src, win, scl=1.0):
    a = src.read(1, window=win).astype(np.float64)
    nd = src.nodata
    bad = ~np.isfinite(a) | ((a == nd) if nd is not None else False) | (a == NODATA)
    a = a * scl
    a[bad] = np.nan
    return a


def load_inflation(path):
    """csv with columns age_class, I_E  ->  dict age_class_index -> 1/sqrt(I_E)"""
    if not path:
        return None
    f = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            ie = float(r["I_E"]); ie = ie / 100 if ie > 1 else ie
            f[AGE_LABELS.index(r["age_class"])] = 1.0 / np.sqrt(max(ie, 1e-3))
    assert len(f) == NC, f"inflation table must cover all age classes: {f}"
    print("inflation factors by age class:", {AGE_LABELS[i]: round(v, 3) for i, v in f.items()})
    return f


def prepare_shapes(key, col, ref_crs, keep=None):
    import geopandas as gpd
    try:
        gdf = gpd.read_file("s3://" + key)
    except Exception as e:                       # fall back to GDAL's own S3 reader
        print("geopandas s3:// read failed (%s); trying /vsis3/" % e)
        gdf = gpd.read_file("/vsis3/" + key)
    if keep is not None:
        gdf = gdf[gdf[col].astype(str).isin(keep)].copy()
    gdf["geometry"] = gdf.geometry.buffer(0)
    gdf = gdf.to_crs(ref_crs.to_wkt())
    names = keep if keep is not None else sorted(gdf[col].astype(str).unique())
    idx = {n: i for i, n in enumerate(names)}
    shapes = [(g, idx[str(nm)]) for g, nm in zip(gdf.geometry, gdf[col]) if g is not None and str(nm) in idx]
    return shapes, list(names)


def main(tag, inflate_csv=None):
    t0 = time.time()
    out_dir = os.path.join("tmp_resum_uncertainty", tag)
    ras_dir = os.path.join(out_dir, "rasters")
    os.makedirs(ras_dir, exist_ok=True)
    infl = load_inflation(inflate_csv)

    R = {n: rasterio.open(p) for n, p in dict(A=A_MEAN, k=K_MEAN, m=M_MEAN, sA=A_SIG, sk=K_SIG, sm=M_SIG,
                                               age=AGE_MEAN, sage=AGE_SIG, area=PIXEL_AREA,
                                               cover=FOREST_COVER).items()}
    ref = R["A"]; H, W, T = ref.height, ref.width, ref.transform
    for n, s in R.items():
        assert s.shape == (H, W), f"{n}: shape {s.shape} != {(H, W)}"
    eco_shapes, ECO_NAMES = prepare_shapes(ECO_SHP, ECO_COL, ref.crs, keep=SELECTED_ECO)
    cont_shapes, CONT_NAMES = prepare_shapes(CONT_SHP, CONT_COL, ref.crs)
    NE, NCONT = len(ECO_NAMES), len(CONT_NAMES)
    eco_to_zone = np.array([ZONES.index(ZONE_OF[e]) for e in ECO_NAMES], dtype=np.int32)
    print("ecoregions:", NE, "continents:", CONT_NAMES, flush=True)

    prof = ref.profile.copy()
    prof.update(dtype="float32", count=1, nodata=NODATA, compress="deflate", tiled=True,
                blockxsize=512, blockysize=512, BIGTIFF="YES")
    ras = {}
    for q in RASTER_Q:
        ras[(q, "mean")] = rasterio.open(os.path.join(ras_dir, f"{q}_mean.tif"), "w", **prof)
        ras[(q, "sd")] = rasterio.open(os.path.join(ras_dir, f"{q}_sd.tif"), "w", **prof)

    # ---- accumulators: group -> size; per quantity: base[g]; per source: sgn/ab/sq[g]
    GSIZE = {"eca": NE * NCONT * NC, "zone": len(ZONES) * NC, "lat": NB * NC, "cell": NCELL * NC}
    base = {g: {q: np.zeros(n) for q in Q} for g, n in GSIZE.items()}
    area_g = {g: np.zeros(n) for g, n in GSIZE.items()}
    acc = {g: {q: {s: dict(sgn=np.zeros(n), ab=np.zeros(n), sq=np.zeros(n)) for s in SRC} for q in Q}
           for g, n in GSIZE.items()}
    # age-term localization by 1-yr stand age (age source only)
    fine_abs = {q: np.zeros(FINE_AGE_MAX + 1) for q in Q}
    fine_sgn = {q: np.zeros(FINE_AGE_MAX + 1) for q in Q}
    fine_sq = {q: np.zeros(FINE_AGE_MAX + 1) for q in Q}
    n_valid = 0; n_signan = 0

    nblk = (H + BLOCK_ROWS - 1) // BLOCK_ROWS
    DBG_ROW0 = int(os.environ.get("RESUM_ROW0", 0)); DBG_MAXB = int(os.environ.get("RESUM_MAX_BLOCKS", 0))
    for b, r0 in enumerate(range(0, H, BLOCK_ROWS)):
        nr = min(BLOCK_ROWS, H - r0); win = Window(0, r0, W, nr)
        if DBG_MAXB and (r0 < DBG_ROW0 or r0 >= DBG_ROW0 + DBG_MAXB * BLOCK_ROWS):
            for key, ds in ras.items():
                ds.write(np.full((nr, W), NODATA, np.float32), 1, window=win)
            continue
        A2 = read_block(R["A"], win, A_SCL)
        outs = {key: np.full((nr, W), NODATA, np.float32) for key in ras}
        if np.all(np.isnan(A2)):
            for key, ds in ras.items():
                ds.write(outs[key], 1, window=win)
            continue
        k2 = read_block(R["k"], win, K_SCL); m2 = read_block(R["m"], win, M_SCL)
        age2 = read_block(R["age"], win)
        area2 = read_block(R["area"], win); cover2 = read_block(R["cover"], win)
        farea2 = np.where(cover2 >= TC_THD, cover2 * 0.01 * area2, 0.0)
        valid = (np.isfinite(A2) & np.isfinite(k2) & np.isfinite(m2) & np.isfinite(age2)
                 & np.isfinite(farea2) & (farea2 > 0))
        if not valid.any():
            for key, ds in ras.items():
                ds.write(outs[key], 1, window=win)
            continue
        vi = np.where(valid)
        A = np.maximum(A2[vi], A_FLOOR); k = np.maximum(k2[vi], K_FLOOR); m = np.maximum(m2[vi], M_FLOOR)
        age = age2[vi]; fa = farea2[vi]
        sig = {}
        signan = np.zeros(A.shape, bool)
        for s, src, scl in (("A", "sA", A_SCL), ("k", "sk", K_SCL), ("m", "sm", M_SCL), ("age", "sage", 1.0)):
            v = read_block(R[src], win, scl)[vi]
            bad = ~np.isfinite(v); v[bad] = 0.0
            if s != "age":
                signan |= bad
            if s in BLOCK_REL:                      # block-CV error floor: sigma >= rel RMSE x parameter value
                v = np.maximum(v, BLOCK_REL[s] * {"A": A, "k": k, "m": m}[s])
            sig[s] = v
        n_valid += A.size; n_signan += signan.sum()

        # ---- group ids
        wt = wtransform(win, T)
        eco = features.rasterize(eco_shapes, out_shape=(nr, W), transform=wt, fill=-1, dtype="int32")[vi]
        cont = features.rasterize(cont_shapes, out_shape=(nr, W), transform=wt, fill=-1, dtype="int32")[vi]
        rows = np.arange(r0, r0 + nr); cols = np.arange(W)
        lat = T.f + T.e * (rows + 0.5); lon = T.c + T.a * (cols + 0.5)
        latband = np.clip(np.floor(lat).astype(int) + 90, 0, NB - 1)
        cellid = (latband[:, None] * 360 + np.clip(np.floor(lon).astype(int) + 180, 0, 359)[None, :])
        ac = np.digitize(age, AGE_EDGES, right=True)                 # 0..3
        gid = {"lat": np.broadcast_to(latband[:, None], (nr, W))[vi] * NC + ac,
               "cell": cellid[vi] * NC + ac}
        in_eco = (eco >= 0) & (cont >= 0)
        gid["eca"] = np.where(in_eco, (eco * NCONT + cont) * NC + ac, -1)
        gid["zone"] = np.where(eco >= 0, eco_to_zone[np.where(eco >= 0, eco, 0)] * NC + ac, -1)
        finf = np.ones(A.shape)
        if infl is not None:
            for i, f in infl.items():
                finf[ac == i] = f
        agebin = np.clip(np.floor(age).astype(int), 0, FINE_AGE_MAX)

        # ---- base and sensitivities (MgC per pixel = density * forest ha)
        b0 = quantities(A, k, m, age)
        sens = {}
        sens["A"] = {q: (quantities(A + sig["A"], k, m, age)[q] - quantities(A - sig["A"], k, m, age)[q]) / 2 * finf for q in Q}
        sens["k"] = {q: (quantities(A, k + sig["k"], m, age)[q] - quantities(A, np.maximum(k - sig["k"], K_FLOOR), m, age)[q]) / 2 * finf for q in Q}
        sens["m"] = {q: (quantities(A, k, m + sig["m"], age)[q] - quantities(A, k, np.maximum(m - sig["m"], M_FLOOR), age)[q]) / 2 * finf for q in Q}
        sens["age"] = {q: (quantities(A, k, m, age + sig["age"])[q] - quantities(A, k, m, np.maximum(age - sig["age"], 0.0))[q]) / 2 for q in Q}

        for q in RASTER_Q:                                   # per-pixel mean and 1-sigma (density units)
            sd = np.sqrt(sum(sens[s][q] ** 2 for s in SRC))
            outs[(q, "mean")][vi] = b0[q].astype(np.float32)
            outs[(q, "sd")][vi] = sd.astype(np.float32)
        for key, ds in ras.items():
            ds.write(outs[key], 1, window=win)

        for g, n in GSIZE.items():
            ids = gid[g]; ok = ids >= 0
            if not ok.any():
                continue
            ii = ids[ok]; fao = fa[ok]
            area_g[g] += np.bincount(ii, weights=fao, minlength=n)
            for q in Q:
                base[g][q] += np.bincount(ii, weights=b0[q][ok] * fao, minlength=n)
                for s in SRC:
                    Sx = sens[s][q][ok] * fao
                    acc[g][q][s]["sgn"] += np.bincount(ii, weights=Sx, minlength=n)
                    acc[g][q][s]["ab"] += np.bincount(ii, weights=np.abs(Sx), minlength=n)
                    acc[g][q][s]["sq"] += np.bincount(ii, weights=Sx * Sx, minlength=n)
        for q in Q:
            Sx = sens["age"][q] * fa
            fine_sgn[q] += np.bincount(agebin, weights=Sx, minlength=FINE_AGE_MAX + 1)
            fine_abs[q] += np.bincount(agebin, weights=np.abs(Sx), minlength=FINE_AGE_MAX + 1)
            fine_sq[q] += np.bincount(agebin, weights=Sx * Sx, minlength=FINE_AGE_MAX + 1)
        if b % 10 == 0 or b == nblk - 1:
            print(f"  block {b+1}/{nblk}  {time.time()-t0:.0f}s", flush=True)

    for ds in list(R.values()) + list(ras.values()):
        ds.close()
    print(f"valid forest pixels: {n_valid}   with A/k/m sigma missing (sigma=0): {n_signan}")

    PG = 1e-9
    # ======================= tables =======================
    def rules_from(g, q, s, sel=None):
        a = acc[g][q][s]
        sgn, ab, sq = (a["sgn"], a["ab"], a["sq"]) if sel is None else (a["sgn"][sel], a["ab"][sel], a["sq"][sel])
        return dict(quadrature=sq.sum(), cell_corr=(sgn ** 2).sum(), full_corr=sgn.sum() ** 2, full_abs=ab.sum() ** 2)

    # ---- summary (global, all rules)
    summary = []
    for q in Q:
        total = base["cell"][q].sum() * PG
        V = {s: rules_from("cell", q, s) for s in SRC}
        for rule in RULES:
            v = {s: V[s][rule] * PG * PG for s in SRC}
            vpar = v["A"] + v["k"] + v["m"]; vt = vpar + v["age"]
            sd = np.sqrt(vt)
            summary.append(dict(quantity=q, rule=rule, total_PgC=round(total, 3),
                                sd_PgC=round(sd, 4), ci90_half=round(CI_Z * sd, 4),
                                sigma_A=round(np.sqrt(v["A"]), 4), sigma_k=round(np.sqrt(v["k"]), 4),
                                sigma_m=round(np.sqrt(v["m"]), 4), sigma_age=round(np.sqrt(v["age"]), 4),
                                share_params_pct=round(100 * vpar / vt, 1) if vt > 0 else np.nan,
                                share_age_pct=round(100 * v["age"] / vt, 1) if vt > 0 else np.nan,
                                share_A_pct=round(100 * v["A"] / vt, 1) if vt > 0 else np.nan,
                                share_k_pct=round(100 * v["k"] / vt, 1) if vt > 0 else np.nan,
                                share_m_pct=round(100 * v["m"] / vt, 1) if vt > 0 else np.nan,
                                inflated="yes" if infl else "no"))
    write_rows(os.path.join(out_dir, "summary.csv"), summary)
    with open(os.path.join(out_dir, "summary.json"), "w") as fh:
        json.dump(dict(tag=tag, inflate_csv=inflate_csv, n_valid=int(n_valid), n_sigma_missing=int(n_signan),
                       rows=summary), fh, indent=1)

    # ---- by age class (cell grouping, ac = id % NC)
    cell_ac = np.arange(GSIZE["cell"]) % NC
    rows = []
    for q in Q:
        tot_all = base["cell"][q].sum()
        for a in range(NC):
            sel = cell_ac == a
            total = base["cell"][q][sel].sum()
            V = {s: rules_from("cell", q, s, sel) for s in SRC}
            vf = {s: V[s]["full_corr"] for s in SRC}; vc = {s: V[s]["cell_corr"] for s in SRC}
            vft = sum(vf.values()); vct = sum(vc.values())
            rows.append(dict(quantity=q, age_class=AGE_LABELS[a], area_Mha=round(area_g["cell"][sel].sum() / 1e6, 3),
                             total_PgC=round(total * PG, 3), share_of_total_pct=round(100 * total / tot_all, 1),
                             sd_fullcorr=round(np.sqrt(vft) * PG, 4), ci90_fullcorr=round(CI_Z * np.sqrt(vft) * PG, 4),
                             sd_cellcorr=round(np.sqrt(vct) * PG, 4),
                             share_params_pct_fullcorr=round(100 * (vf["A"] + vf["k"] + vf["m"]) / vft, 1) if vft > 0 else np.nan,
                             share_age_pct_fullcorr=round(100 * vf["age"] / vft, 1) if vft > 0 else np.nan,
                             share_params_pct_cellcorr=round(100 * (vc["A"] + vc["k"] + vc["m"]) / vct, 1) if vct > 0 else np.nan,
                             S_age_PgC=round(acc["cell"][q]["age"]["sgn"][sel].sum() * PG, 5),
                             S_A_PgC=round(acc["cell"][q]["A"]["sgn"][sel].sum() * PG, 5),
                             S_k_PgC=round(acc["cell"][q]["k"]["sgn"][sel].sum() * PG, 5),
                             S_m_PgC=round(acc["cell"][q]["m"]["sgn"][sel].sum() * PG, 5)))
    write_rows(os.path.join(out_dir, "by_age_class.csv"), rows)

    # ---- by zone x age class and by zone (full_corr within group)
    def group_rows(g, idx_to_cols, header):
        out = []
        n = GSIZE[g]
        for i in range(n):
            if area_g[g][i] <= 0:
                continue
            for q in Q:
                S = {s: acc[g][q][s]["sgn"][i] * PG for s in SRC}
                vt = sum(v * v for v in S.values())
                sd = np.sqrt(vt)
                out.append(dict(zip(header, idx_to_cols(i)), quantity=q, area_Mha=round(area_g[g][i] / 1e6, 4),
                                mean_PgC=round(base[g][q][i] * PG, 5), sd_PgC=round(sd, 5), ci90_PgC=round(CI_Z * sd, 5),
                                S_age_PgC=round(S["age"], 6), S_A_PgC=round(S["A"], 6), S_k_PgC=round(S["k"], 6),
                                S_m_PgC=round(S["m"], 6),
                                share_age_pct=round(100 * S["age"] ** 2 / vt, 1) if vt > 0 else np.nan))
        return out
    write_rows(os.path.join(out_dir, "by_zone_ageclass.csv"),
               group_rows("zone", lambda i: [ZONES[i // NC], AGE_LABELS[i % NC]], ["zone", "age_class"]))
    # by zone (sum over age classes)
    rows = []
    for z in range(len(ZONES)):
        sel = np.arange(GSIZE["zone"]) // NC == z
        for q in Q:
            S = {s: acc["zone"][q][s]["sgn"][sel].sum() * PG for s in SRC}
            vt = sum(v * v for v in S.values()); sd = np.sqrt(vt)
            rows.append(dict(zone=ZONES[z], quantity=q, area_Mha=round(area_g["zone"][sel].sum() / 1e6, 3),
                             mean_PgC=round(base["zone"][q][sel].sum() * PG, 4), sd_PgC=round(sd, 4),
                             ci90_PgC=round(CI_Z * sd, 4), S_age_PgC=round(S["age"], 5), S_A_PgC=round(S["A"], 5),
                             S_k_PgC=round(S["k"], 5), S_m_PgC=round(S["m"], 5),
                             share_age_pct=round(100 * S["age"] ** 2 / vt, 1) if vt > 0 else np.nan))
    write_rows(os.path.join(out_dir, "by_zone.csv"), rows)

    # ---- flux tables in the OLD column layout (donut / IPCC / zone-bar / latitude scripts)
    rows = []
    for i in range(GSIZE["eca"]):
        ar = area_g["eca"][i]
        if ar <= 0:
            continue
        e, c, a = i // (NCONT * NC), (i // NC) % NCONT, i % NC
        S = {s: acc["eca"]["flux_2020"][s]["sgn"][i] for s in SRC}
        sd_coh = np.sqrt(sum(v * v for v in S.values()))
        rows.append(dict(ecoregion=ECO_NAMES[e], continent=CONT_NAMES[c], age_class=AGE_LABELS[a],
                         area_Mha=round(ar / 1e6, 4), rate_mean_MgCha_yr=round(base["eca"]["flux_2020"][i] / ar, 4),
                         rate_sd_MgCha_yr=round(sd_coh / ar, 4), flux_mean_PgC_yr=round(base["eca"]["flux_2020"][i] * PG, 5),
                         flux_sd_PgC_yr=round(sd_coh * PG, 5), S_age_PgC=round(S["age"] * PG, 6),
                         S_A_PgC=round(S["A"] * PG, 6), S_k_PgC=round(S["k"] * PG, 6), S_m_PgC=round(S["m"] * PG, 6)))
    write_rows(os.path.join(out_dir, "flux_by_ecoregion_continent_ageclass.csv"), rows)
    rows = []
    for i in range(GSIZE["lat"]):
        ar = area_g["lat"][i]
        if ar <= 0:
            continue
        L, a = i // NC, i % NC
        S = {s: acc["lat"]["flux_2020"][s]["sgn"][i] for s in SRC}
        sd_coh = np.sqrt(sum(v * v for v in S.values()))
        rows.append(dict(lat_band=L - 90, age_class=AGE_LABELS[a], area_Mha=round(ar / 1e6, 4),
                         rate_mean_MgCha_yr=round(base["lat"]["flux_2020"][i] / ar, 4), rate_sd_MgCha_yr=round(sd_coh / ar, 4),
                         flux_mean_PgC_yr=round(base["lat"]["flux_2020"][i] * PG, 5), flux_sd_PgC_yr=round(sd_coh * PG, 5),
                         S_age_PgC=round(S["age"] * PG, 6), S_A_PgC=round(S["A"] * PG, 6),
                         S_k_PgC=round(S["k"] * PG, 6), S_m_PgC=round(S["m"] * PG, 6)))
    write_rows(os.path.join(out_dir, "flux_by_latitude_ageclass.csv"), rows)

    # ---- variance decomposition tables in the cell-183 layout
    MET = {"current": "current_stock", "unrealized": "unrealized_max", "flux": "flux_2020",
           "unrealized_2050": "unrealized_2050"}
    def decomp(g, idx_to_cols, header, fname):
        rows = []
        for i in range(GSIZE[g]):
            if area_g[g][i] <= 0:
                continue
            for mk, q in MET.items():
                rows.append(dict(zip(header, idx_to_cols(i)), metric=mk, mean_PgC=round(base[g][q][i] * PG, 6),
                                 **{f"S_{s}_PgC": round(acc[g][q][s]["sgn"][i] * PG, 6) for s in SRC}))
        write_rows(os.path.join(out_dir, fname), rows)
    # biome x age: collapse continents
    biome_rows = []
    for e in range(NE):
        for a in range(NC):
            sel = np.array([(e * NCONT + c) * NC + a for c in range(NCONT)])
            if area_g["eca"][sel].sum() <= 0:
                continue
            for mk, q in MET.items():
                biome_rows.append(dict(gez_name=ECO_NAMES[e], gez_abbrev=GEZ_ABBR[ECO_NAMES[e]], age_class=AGE_LABELS[a],
                                       metric=mk, mean_PgC=round(base["eca"][q][sel].sum() * PG, 6),
                                       **{f"S_{s}_PgC": round(acc["eca"][q][s]["sgn"][sel].sum() * PG, 6) for s in SRC}))
    write_rows(os.path.join(out_dir, "variance_decomp_by_biome_ageclass.csv"), biome_rows)
    decomp("zone", lambda i: [ZONES[i // NC], AGE_LABELS[i % NC]], ["zone", "age_class"], "variance_decomp_by_zone_ageclass.csv")
    decomp("lat", lambda i: [i // NC - 90, AGE_LABELS[i % NC]], ["lat_band", "age_class"], "variance_decomp_by_latitude_ageclass.csv")

    # ---- age localization
    rows = []
    for q in Q:
        for rule, arr in (("abs", fine_abs[q]), ("sq", fine_sq[q])):
            cum = np.cumsum(arr) / max(arr.sum(), 1e-300)
            rows.append(dict(quantity=q, rule=rule, share_below_30_pct=round(100 * cum[29], 1),
                             share_below_50_pct=round(100 * cum[49], 1), share_below_100_pct=round(100 * cum[99], 1),
                             share_above_100_pct=round(100 * (1 - cum[99]), 1)))
    write_rows(os.path.join(out_dir, "age_localization.csv"), rows)
    np.savez(os.path.join(out_dir, "age_localization.npz"), quantities=np.array(Q),
             fine_abs=np.array([fine_abs[q] for q in Q]) * PG, fine_sgn=np.array([fine_sgn[q] for q in Q]) * PG,
             fine_sq=np.array([fine_sq[q] for q in Q]) * PG * PG)

    # ---- per-1deg-cell signed sums (three quantities)
    cell_ids = np.arange(NCELL)
    for q in RASTER_Q:
        rows = []
        for cid in cell_ids:
            sel = slice(cid * NC, cid * NC + NC)
            ar = area_g["cell"][sel].sum()
            if ar <= 0:
                continue
            rows.append(dict(lat_min=cid // 360 - 90, lon_min=cid % 360 - 180, area_Mha=round(ar / 1e6, 4),
                             total_PgC=round(base["cell"][q][sel].sum() * PG, 6),
                             **{f"S_{s}_PgC": round(acc["cell"][q][s]["sgn"][sel].sum() * PG, 6) for s in SRC}))
        write_rows(os.path.join(out_dir, f"cells_{q}.csv"), rows)

    print("\n" + "=" * 100)
    for r in summary:
        if r["rule"] in ("full_corr", "cell_corr"):
            print(f"{r['quantity']:16s} {r['rule']:10s} {r['total_PgC']:8.3f}  sd {r['sd_PgC']:7.3f}  ci90 {r['ci90_half']:7.3f}"
                  f"   params {r['share_params_pct']:5.1f}%  age {r['share_age_pct']:5.1f}%")
    print(f"\nWritten to {out_dir}/   ({time.time()-t0:.0f}s)")


def write_rows(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    os.chdir(os.path.expanduser("~/codes"))
    tag = sys.argv[1] if len(sys.argv) > 1 else "E_only"
    infl = sys.argv[2] if len(sys.argv) > 2 else None
    main(tag, infl)
