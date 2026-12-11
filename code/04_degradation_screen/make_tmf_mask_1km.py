#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Build a 1-km degraded-forest mask on the analysis grid from JRC-TMF v1.2025.

Inputs : a folder of TMF DegradationYear tiles (and, optionally, matching
         DeforestationYear tiles) -- 10x10 deg GeoTIFFs from
         forobs.jrc.ec.europa.eu/TMF or the source.coop COG mirror.
Outputs: tmf_degraded_frac_1km.tif  (float32 fraction 0-1 on the analysis grid)
         tmf_degraded_mask_1km.tif  (uint8 0/1, fraction >= FRAC_MIN)
Then set DEGR_MASK_PATH = tmf_degraded_mask_1km.tif and rerun c10b + C740.

Definition: degraded = first degradation in 1982..YEAR_MAX and NOT deforested
by YEAR_MAX (deforested pixels are not forest in 2020 and are excluded by the
analysis masks anyway; removing them here keeps precision/recall clean).
"""
import glob, os, time
import numpy as np
import rasterio
from rasterio.vrt import WarpedVRT
from rasterio.enums import Resampling
from rasterio.windows import Window

# ---------------- config ----------------
DEG_DIR   = "tmf/degradation_year"     # JRC_TMF_DegradationYear_* tiles
DEF_DIR   = "tmf/deforestation_year"   # optional; "" to skip the exclusion
BIN_DIR   = "tmf/binary_tiles"         # per-tile uint8 intermediates
GRID_TMPL = ("CR_map_uncertainity/"
             "median_forest_age_2020_Besnard_reprojected.tif")  # analysis grid
YEAR_MAX  = 2020
# Two masks: 'ever' (first degradation <= YEAR_MAX) and 'recent' (2005..YEAR_MAX,
# recent enough that biomass deficits plausibly persist -- the fair-recall
# companion). Each gets its own binaries, fraction and mask.
WINDOWS = [
    ("ever",   None, "CR_map_uncertainity/agb_reference/tmf_degraded_frac_1km.tif",
                     "CR_map_uncertainity/agb_reference/tmf_degraded_mask_1km.tif"),
    ("recent", 2005, "CR_map_uncertainity/agb_reference/tmf_degraded_recent_frac_1km.tif",
                     "CR_map_uncertainity/agb_reference/tmf_degraded_recent_mask_1km.tif"),
]
FRAC_MIN  = 0.10        # 1-km cell counts as degraded if >=10% of its 30-m
                        # pixels were degraded by YEAR_MAX (report 0.05/0.20
                        # sensitivity alongside)
BLOCK     = 4096

# ---------------- step 1: per-tile binary (per window) ----------------
t0 = time.time()
tiles = sorted(glob.glob(os.path.join(DEG_DIR, "*.tif")))
assert tiles, "no DegradationYear tiles found in " + DEG_DIR
for wname, ymin, _, _ in WINDOWS:
  bdir = BIN_DIR + "_" + wname
  os.makedirs(bdir, exist_ok=True)
  for tp in tiles:
    out = os.path.join(bdir, "bin_" + os.path.basename(tp))
    if os.path.exists(out):
        continue
    dsrc = rasterio.open(tp)
    fsrc = None
    if DEF_DIR:
        cand = os.path.join(DEF_DIR, os.path.basename(tp)
                            .replace("Degradation", "Deforestation"))
        fsrc = rasterio.open(cand) if os.path.exists(cand) else None
        if fsrc is None:
            print("  note: no DeforestationYear twin for",
                  os.path.basename(tp), "-> skipping the exclusion there")
    prof = dsrc.profile.copy()
    prof.update(dtype="uint8", nodata=255, compress="ZSTD", tiled=True,
                blockxsize=512, blockysize=512, BIGTIFF="IF_SAFER")
    with rasterio.open(out, "w", **prof) as o:
        for r0 in range(0, dsrc.height, BLOCK):
            nr = min(BLOCK, dsrc.height - r0)
            win = Window(0, r0, dsrc.width, nr)
            dy = dsrc.read(1, window=win)
            lo = 1 if ymin is None else ymin
            deg = (dy >= lo) & (dy <= YEAR_MAX)
            if fsrc is not None:
                fy = fsrc.read(1, window=win)
                deg &= ~((fy > 0) & (fy <= YEAR_MAX))
            o.write(deg.astype("uint8"), 1, window=win)
    print("  binary [%s]:" % wname, os.path.basename(out),
          "%.1f min" % ((time.time()-t0)/60))

# ---------------- step 2+3 per window: mosaic, warp, threshold --------------
tmpl = rasterio.open(GRID_TMPL)
T, W, H, CRS = tmpl.transform, tmpl.width, tmpl.height, tmpl.crs
for wname, ymin, OUT_FRAC, OUT_MASK in WINDOWS:
    bdir = BIN_DIR + "_" + wname
    vrtp = "tmf_binary_%s.vrt" % wname
    os.system("gdalbuildvrt -srcnodata 255 -vrtnodata 255 %s %s"
              % (vrtp, os.path.join(bdir, "*.tif")))
    vrt = WarpedVRT(rasterio.open(vrtp), crs=CRS, transform=T,
                    width=W, height=H, resampling=Resampling.average,
                    dtype="float32", src_nodata=255, nodata=np.nan)
    prof = tmpl.profile.copy()
    prof.update(dtype="float32", nodata=-9999, compress="LZW", tiled=True,
                blockxsize=256, blockysize=256)
    pm = dict(prof); pm.update(dtype="uint8", nodata=255)
    n_deg = 0.0; nat = 0.0
    with rasterio.open(OUT_FRAC, "w", **prof) as of, \
         rasterio.open(OUT_MASK, "w", **pm) as om:
        for r0 in range(0, H, 512):
            nr = min(512, H - r0)
            win = Window(0, r0, W, nr)
            fr = vrt.read(1, window=win)
            lat = T.f + (r0 + np.arange(nr) + 0.5) * T.e
            pa = (0.0089831528 * 111.32) ** 2 * 100 * np.cos(np.radians(lat))
            good = np.isfinite(fr)
            nat += (np.where(good, fr, 0) * pa[:, None]).sum()
            msk = np.where(good, (fr >= FRAC_MIN).astype("uint8"), 255)
            n_deg += ((msk == 1) * pa[:, None]).sum()
            of.write(np.where(good, fr, -9999).astype("float32"), 1, window=win)
            om.write(msk, 1, window=win)
    print("[%s] cells >= %.2f: ~%.0f Mha | NATIVE-EQUIVALENT degraded area "
          "(sum frac*area): ~%.0f Mha  <- compare THIS to published native "
          "areas (Vancutsem/Bourgoin), not the cell count"
          % (wname, FRAC_MIN, n_deg / 1e6, nat / 1e6))
    print("  ", OUT_FRAC, "|", OUT_MASK)
print("done in %.1f min" % ((time.time() - t0) / 60))
