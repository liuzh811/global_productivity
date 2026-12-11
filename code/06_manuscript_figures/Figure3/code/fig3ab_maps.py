#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 3a/3b - Global maps of
  (a) the current (2020) trajectory-implied AGC stock (Mg C ha-1)
  (b) the maximum unrealized AGC potential (Mg C ha-1)

Inputs : data/current_2020_AGBc_mean.tif     (1-km global grid, Mg C ha-1)
         data/unrealized_max_AGBc_mean.tif   (1-km global grid, Mg C ha-1)
Outputs: output/fig3a_current_2020_AGC_map.png
         output/fig3b_unrealized_max_AGC_map.png

(File names keep the "AGBc" tag used by the processing pipeline; the values are
aboveground carbon density, AGC = 0.5 x AGB.)

Rasters are block-averaged COARSEN x COARSEN for display only. Each map uses a
continuous YlGn scale from 0 to its own 98th percentile.
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import rioxarray as rxr
import cartopy.crs as ccrs
import cartopy.feature as cfeature

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE.parent / "data"
OUT_DIR = HERE.parent / "output"
OUT_DIR.mkdir(exist_ok=True)

COARSEN = 5           # display aggregation factor (1 km -> ~5 km)

METRICS = [("current_2020", "Current AGC stock (2020)", "fig3a_current_2020_AGC_map.png"),
           ("unrealized_max", "Maximum unrealized AGC", "fig3b_unrealized_max_AGC_map.png")]


def load_coarse(path, factor=COARSEN):
    da = rxr.open_rasterio(path, masked=True).squeeze()
    if factor and factor > 1:
        da = da.coarsen(x=factor, y=factor, boundary="trim").mean()
    return da


def make_map(da, cmap, vmax, title, cbar_label, fname, vmin=0):
    fig, ax = plt.subplots(figsize=(10, 5.5), subplot_kw={"projection": ccrs.PlateCarree()})
    im = da.plot(ax=ax, cmap=cmap, vmin=vmin, vmax=vmax,
                 transform=ccrs.PlateCarree(), add_colorbar=False)
    ax.add_feature(cfeature.COASTLINE, linewidth=0.3)
    ax.set_global(); ax.set_title(title, fontsize=14)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel(""); ax.set_ylabel("")
    plt.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.04, label=cbar_label)
    plt.tight_layout()
    p = OUT_DIR / fname
    plt.savefig(p, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("saved", p)


def main():
    for met, title, fname in METRICS:
        mean = load_coarse(DATA_DIR / f"{met}_AGBc_mean.tif")
        vmax = float(np.nanpercentile(mean, 98))
        print(f"{met}: colour-scale max (98th pct of display grid) = {vmax:.1f} Mg C ha-1")
        make_map(mean, "YlGn", vmax, f"{title} (Mg C ha$^{{-1}}$)", "Mg C ha$^{-1}$", fname)


if __name__ == "__main__":
    main()
