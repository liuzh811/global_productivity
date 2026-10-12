#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 2b - Latitudinal profile of the 2020 AGC accumulation rate
(Mg C ha-1 yr-1) with a source-coherent 90% confidence band; latitude on the y-axis.

Input  : data/growthrate_2020_by_latitude_ageclass.csv
         one row per 1-degree latitude band x age class, with columns
         lat_band, age_class, area_Mha, flux_mean_PgC_yr,
         S_age_PgC, S_A_PgC, S_k_PgC, S_m_PgC (signed per-source sums)
Output : output/fig2b_agc_accumulation_2020_latitude.png

Rows are summed over age classes within each band. The area-weighted rate is
flux / area. The uncertainty treats each error source (forest age, Amax, k, m)
as fully spatially correlated within itself and independent across sources:
the SIGNED per-source sums S_s are added across groups first, and the band's
standard deviation is sqrt(sum_s S_s^2). The 90% CI is 1.645 x sd.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE.parent / "data"
OUT_DIR = HERE.parent / "output"
OUT_DIR.mkdir(exist_ok=True)

CSV_LAT = DATA_DIR / "growthrate_2020_by_latitude_ageclass.csv"
CI_Z = 1.645
S_COLS = ["S_age_PgC", "S_A_PgC", "S_k_PgC", "S_m_PgC"]

FONT_BASE = 14
mpl.rcParams.update({
    "font.size": FONT_BASE, "axes.titlesize": FONT_BASE + 1, "axes.labelsize": FONT_BASE,
    "xtick.labelsize": FONT_BASE - 2, "ytick.labelsize": FONT_BASE - 2,
    "legend.fontsize": FONT_BASE - 2,
})


def coherent_sd(d):
    """Source-coherent flux sd (Pg C yr-1) from signed per-source sums."""
    return np.sqrt(sum(d[c] ** 2 for c in S_COLS))


def main():
    df = pd.read_csv(CSV_LAT)
    g = (df.groupby("lat_band")
           .agg(area=("area_Mha", "sum"), flux=("flux_mean_PgC_yr", "sum"),
                **{c: (c, "sum") for c in S_COLS})
           .reset_index().sort_values("lat_band"))
    rate = g["flux"].values / g["area"].values * 1e3        # Pg C / Mha -> Mg C ha-1
    rsd = coherent_sd(g).values / g["area"].values * 1e3
    lat = g["lat_band"].values
    lo = np.clip(rate - CI_Z * rsd, 0, None)
    hi = rate + CI_Z * rsd

    fig, ax = plt.subplots(figsize=(6, 10))
    ax.fill_betweenx(lat, lo, hi, color="#1a9850", alpha=0.2, linewidth=0)
    ax.plot(rate, lat, color="#1a9850", lw=2.2, label="AGC accumulation (90% CI)")
    ax.set_ylabel("Latitude (deg)")
    ax.set_xlabel("AGC accumulation (Mg C ha$^{-1}$ yr$^{-1}$)")
    ax.set_title("Latitudinal pattern of 2020 AGC accumulation")
    ax.grid(True, ls="--", alpha=0.3)
    ax.margins(y=0)
    ax.set_xlim(left=0)
    ax.legend()
    plt.tight_layout()

    p = OUT_DIR / "fig2b_agc_accumulation_2020_latitude.png"
    plt.savefig(p, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("saved", p)


if __name__ == "__main__":
    main()
