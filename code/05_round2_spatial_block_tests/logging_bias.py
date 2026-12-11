#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
logging_bias.py -- magnitude of the bias from undetected low-intensity selective logging
(round-2 Reviewer 2, comment on 2.1).

Logic (first order, consistent with Methods Section 5):
  * where logging / degradation is not detected, the stand keeps its mapped (old) age and the
    curve assigns it the near-asymptote growth rate G_model; the real stand is recovering
    from a partial biomass loss at a post-logging rate G_log taken from the literature.
    Missed accumulation = area x (G_log - G_model).
  * the affected area is taken from the independent JRC-TMF degradation record
    (Vancutsem et al. 2021; first degradation 1982-2020 and not deforested), restricted to
    forest pixels (cover >= 20 %) whose mapped age shows NO detected disturbance (age > 34 yr)
    and that our biomass-deficit screen did NOT flag (so they are not already re-anchored).
    Two windows: 'ever' (1982-2020) and 'recent' (2005-2020, inside the ~20-30 yr recovery
    window of logged stands).
  * reported for the tropical moist domain the TMF record covers; per climate zone totals
    use the GEZ zones.

Outputs: round2/out/logging_bias/logging_bias_strata.csv and summary.json
"""
import os, json, time
import numpy as np
import rasterio
from rasterio.windows import Window, transform as wtransform
from rasterio import features

ROOT = "/home/ubuntu/codes/secondforest_ms/round2"
OUT = os.path.join(ROOT, "out", "logging_bias"); os.makedirs(OUT, exist_ok=True)
CODES = "/home/ubuntu/codes"
FLUX = os.path.join(CODES, "tmp_resum_uncertainty/A_to_E/rasters/flux_2020_mean.tif")      # MgC/ha/yr
AGE = os.path.join(CODES, "CR_map_uncertainity/median_forest_age_2020_Besnard_reprojected.tif")
TMF_EVER = os.path.join(CODES, "CR_map_uncertainity/agb_reference/tmf_degraded_mask_1km.tif")
TMF_REC = os.path.join(CODES, "CR_map_uncertainity/agb_reference/tmf_degraded_recent_mask_1km.tif")
TMF_FRAC_EVER = os.path.join(CODES, "CR_map_uncertainity/agb_reference/tmf_degraded_frac_1km.tif")
TMF_FRAC_REC = os.path.join(CODES, "CR_map_uncertainity/agb_reference/tmf_degraded_recent_frac_1km.tif")
CAND = os.path.join(CODES, "tmp_comment_diagnostics/tm_degradation_candidates_1km.tif")      # 0 none 1 central 2 significant
PIXEL_AREA = "/vsis3/forest-productivity-do-not-delete/vector-data/da_area_ha_1km.tif"
FOREST_COVER = "/vsis3/forest-productivity-do-not-delete/input-data/forest_cover/forest_cover_2020.tif"
GEZ = os.path.join(ROOT, "data/gez2010/gez_2010_wgs84_simplified.shp")
TC_THD = 20.0; AGE_DETECT = 34.0; BLOCK = 256
ZONES = ["Boreal", "Temperate", "Subtropical", "Tropical"]


def rd(ds, win):
    a = ds.read(1, window=win).astype(np.float64)
    nd = ds.nodata
    if nd is not None: a[a == nd] = np.nan
    return a


def main():
    t0 = time.time()
    R = {k: rasterio.open(p) for k, p in dict(flux=FLUX, age=AGE, ever=TMF_EVER, rec=TMF_REC, fever=TMF_FRAC_EVER,
                                              frec=TMF_FRAC_REC, cand=CAND, area=PIXEL_AREA, cover=FOREST_COVER).items()}
    ref = R["flux"]; H, W, T = ref.height, ref.width, ref.transform
    for k, d in R.items(): assert d.shape == (H, W), k
    import geopandas as gpd
    g = gpd.read_file(GEZ); g = g[g.geometry.notnull()].copy(); g["geometry"] = g.geometry.buffer(0)
    g = g.to_crs(ref.crs)
    zone_of = {"Boreal": 0, "Temperate": 1, "Subtropical": 2, "Tropical": 3}
    shapes = []
    for geom, name in zip(g.geometry, g["gez_name"].astype(str)):
        z = next((zone_of[k] for k in zone_of if name.startswith(k)), None)
        if z is not None: shapes.append((geom, z + 1))
    tm_shapes = [(geom, 1) for geom, name in zip(g.geometry, g["gez_name"].astype(str))
                 if name.lower().startswith("tropical") and ("rainforest" in name.lower() or "moist" in name.lower())]
    # strata: zone x window(ever/recent) x detected(age<=34) x candidate class (0 none, 1 central, 2 significant)  -> area (ha), flux (MgC/yr), frac-weighted area
    acc = {}
    def add(key, a, f, fa):
        d = acc.setdefault(key, np.zeros(3)); d += [a, f, fa]
    for r0 in range(0, H, BLOCK):
        nr = min(BLOCK, H - r0); win = Window(0, r0, W, nr)
        flux = rd(R["flux"], win)
        if np.all(np.isnan(flux)): continue
        age = rd(R["age"], win); area = rd(R["area"], win); cover = rd(R["cover"], win)
        farea = np.where(cover >= TC_THD, cover * 0.01 * area, 0.0)
        valid = np.isfinite(flux) & np.isfinite(age) & (farea > 0)
        if not valid.any(): continue
        ever = R["ever"].read(1, window=win); rec = R["rec"].read(1, window=win); cand = R["cand"].read(1, window=win)
        fev = rd(R["fever"], win); frc = rd(R["frec"], win)
        wt = wtransform(win, T)
        zone = features.rasterize(shapes, out_shape=(nr, W), transform=wt, fill=0, dtype="uint8")
        tm = features.rasterize(tm_shapes, out_shape=(nr, W), transform=wt, fill=0, dtype="uint8") > 0
        detected = age <= AGE_DETECT
        for zi, zn in enumerate(ZONES + ["TropicalMoist"]):
            zm = (tm if zn == "TropicalMoist" else (zone == zi + 1)) & valid
            if not zm.any(): continue
            for wname, mk, fr in (("ever", ever == 1, fev), ("recent", rec == 1, frc), ("all_forest", np.ones_like(zm), None)):
                for det in (False, True):
                    for cflag in (0, 1, 2):
                        m = zm & mk & (detected == det) & (cand == cflag)
                        if not m.any(): continue
                        fa = farea[m]; fl = flux[m]
                        frw = fa * np.nan_to_num(fr[m], nan=0.0) if fr is not None else fa
                        add((zn, wname, det, cflag), fa.sum(), (fl * fa).sum(), frw.sum())
        if (r0 // BLOCK) % 10 == 0: print(r0, round(time.time() - t0), "s", flush=True)
    import csv
    rows = []
    for (zn, wname, det, cflag), (a, f, fa) in acc.items():
        rows.append(dict(zone=zn, tmf_window=wname, age_detected=det, screen_flagged=cflag, area_Mha=a / 1e6,
                         frac_weighted_area_Mha=fa / 1e6, modelled_flux_PgC_yr=f / 1e9,
                         mean_modelled_rate_MgC_ha_yr=(f / a if a > 0 else np.nan)))
    with open(os.path.join(OUT, "logging_bias_strata.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print("done", round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main()
