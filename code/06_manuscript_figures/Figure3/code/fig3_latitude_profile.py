#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 3 (latitudinal panel) - Latitudinal profile of the current (2020) AGC
stock and the maximum unrealized AGC potential (Pg C per 1-degree band) with
90% confidence bands; latitude on the y-axis.

Input  : data/carbon_by_latitude_ageclass.csv
         one row per 1-degree band x age class x metric, columns
         lat_band, age_class, metric, mean_PgC, sd_sys_PgC, CIlo_PgC, CIhi_PgC
Output : output/fig3_carbon_latitude_profile.png

Rows are summed over age classes within each band. The band's sd is the linear
sum of the per-age-class systematic sd (sd_sys_PgC), i.e. the conservative,
fully-correlated bound. 90% CI = 1.645 x sd, lower bound floored at 0.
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

SRC_CSV = DATA_DIR / "carbon_by_latitude_ageclass.csv"
CI_Z = 1.645

FONT_BASE = 15
mpl.rcParams.update({
    "font.size": FONT_BASE, "axes.titlesize": FONT_BASE + 1, "axes.labelsize": FONT_BASE,
    "xtick.labelsize": FONT_BASE - 2, "ytick.labelsize": FONT_BASE - 2,
    "legend.fontsize": FONT_BASE - 1,
})
METRICS = [("current_2020", "Current", "#2166ac"),
           ("unrealized_max", "Max unrealized", "#b2182b")]


def main():
    df = pd.read_csv(SRC_CSV)
    fig, ax = plt.subplots(figsize=(8, 10))
    for met, lab, col in METRICS:
        sub = df[df["metric"] == met]
        g = (sub.groupby("lat_band")
                .agg(mean=("mean_PgC", "sum"), sd=("sd_sys_PgC", "sum"))
                .reset_index().sort_values("lat_band"))
        lat = g["lat_band"].values
        mean = g["mean"].values
        sd = g["sd"].values
        lo = np.clip(mean - CI_Z * sd, 0, None)
        hi = mean + CI_Z * sd
        ax.fill_betweenx(lat, lo, hi, color=col, alpha=0.18, linewidth=0)
        ax.plot(mean, lat, color=col, lw=2.2, label=lab)
    ax.axvline(0, color="0.7", lw=0.8)
    ax.set_xlabel("AGC (Pg C per 1° band)")
    ax.set_ylabel("Latitude (deg)")
    ax.set_title("Latitudinal profile of current and\nmax unrealized AGC (90% CI)")
    ax.grid(True, ls="--", alpha=0.3)
    ax.legend()
    plt.tight_layout()

    p = OUT_DIR / "fig3_carbon_latitude_profile.png"
    plt.savefig(p, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("saved", p)


if __name__ == "__main__":
    main()
