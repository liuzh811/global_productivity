#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 2a - Global map of the 2020 aboveground-carbon (AGC) accumulation rate
(Mg C ha-1 yr-1) on forest land.

Input  : data/growthrate_2020_mean.tif   (1-km global grid, single band, Mg C ha-1 yr-1)
Output : output/fig2a_agc_accumulation_2020_map.png

The 1-km raster is block-averaged 10x10 (~10 km) for display only; the colour
scale is categorical in 0.05 Mg C ha-1 yr-1 steps from 0 to 1.75 (values above
1.75 fall in the open-ended top class).
"""
import os
from pathlib import Path

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
import rioxarray as rxr
import cartopy.crs as ccrs
import cartopy.feature as cfeature

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE.parent / "data"
OUT_DIR = HERE.parent / "output"
OUT_DIR.mkdir(exist_ok=True)

MEAN_TIF = DATA_DIR / "growthrate_2020_mean.tif"
COARSEN = 10          # display aggregation factor (1 km -> ~10 km)

FONT_BASE = 14
mpl.rcParams.update({
    "font.size": FONT_BASE, "axes.titlesize": FONT_BASE + 1, "axes.labelsize": FONT_BASE,
    "xtick.labelsize": FONT_BASE - 2, "ytick.labelsize": FONT_BASE - 2,
})


def load_coarse(path):
    da = rxr.open_rasterio(path, masked=True).squeeze()
    if COARSEN and COARSEN > 1:
        da = da.coarsen(x=COARSEN, y=COARSEN, boundary="trim").mean()
    return da


def main():
    mean = load_coarse(MEAN_TIF)
    bm = np.round(np.arange(0, 1.75 + 1e-9, 0.05), 2)     # <0.05, 0.05-0.10, ..., >1.75
    cmap = plt.get_cmap("YlGnBu", len(bm))
    norm = BoundaryNorm(bm, ncolors=cmap.N, extend="max")

    fig, ax = plt.subplots(figsize=(10, 5.5), subplot_kw={"projection": ccrs.PlateCarree()})
    im = mean.plot(ax=ax, cmap=cmap, norm=norm, transform=ccrs.PlateCarree(), add_colorbar=False)
    ax.add_feature(cfeature.COASTLINE, linewidth=0.3)
    ax.set_global()
    ax.set_title("AGC accumulation rate in 2020")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel(""); ax.set_ylabel("")
    cb = plt.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.04,
                      extend="max", ticks=np.arange(0, 1.76, 0.25))
    cb.set_label("Mg C ha$^{-1}$ yr$^{-1}$")
    plt.tight_layout()

    p = OUT_DIR / "fig2a_agc_accumulation_2020_map.png"
    plt.savefig(p, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("saved", p)


if __name__ == "__main__":
    main()
