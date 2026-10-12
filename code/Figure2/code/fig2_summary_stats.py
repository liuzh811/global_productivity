#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 2 - summary statistics of 2020 AGC accumulation quoted in the Results:
  (1) climate zone x age class
  (2) by age class (summed across zones)
  (3) by climate zone (summed across age classes)
  (4) global total
  (5) coarse split: <=100 vs >100 years
Each total is reported with forest area (Mha), total flux (Pg C yr-1) and the
area-weighted mean rate (Mg C ha-1 yr-1), all with a source-coherent 90% CI.

Input  : data/growthrate_2020_by_ecoregion_continent_ageclass.csv
Output : output/fig2_summary_stats.csv (tidy) + printed tables

Uncertainty aggregation: the signed per-source sums S_s are added across all
groups being pooled BEFORE squaring, sd = sqrt(sum_s S_s^2); per-group sd's are
never summed. 90% CI = 1.645 x sd.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE.parent / "data"
OUT_DIR = HERE.parent / "output"
OUT_DIR.mkdir(exist_ok=True)

CSV_ECO = DATA_DIR / "growthrate_2020_by_ecoregion_continent_ageclass.csv"
OUT_CSV = OUT_DIR / "fig2_summary_stats.csv"
CI_Z = 1.645
S_COLS = ["S_age_PgC", "S_A_PgC", "S_k_PgC", "S_m_PgC"]
AGE_LABELS = ["0-20", "21-50", "51-100", ">100"]
AGE_GROUP = {"0-20": "<=100", "21-50": "<=100", "51-100": "<=100", ">100": ">100"}
ZONES = ["Boreal", "Temperate", "Subtropical", "Tropical"]
ZONE_OF = {
    "Boreal coniferous forest": "Boreal", "Boreal mountain system": "Boreal",
    "Boreal tundra woodland": "Boreal",
    "Temperate continental forest": "Temperate", "Temperate mountain system": "Temperate",
    "Temperate oceanic forest": "Temperate",
    "Subtropical dry forest": "Subtropical", "Subtropical humid forest": "Subtropical",
    "Subtropical mountain system": "Subtropical",
    "Tropical dry forest": "Tropical", "Tropical moist forest": "Tropical",
    "Tropical mountain system": "Tropical", "Tropical rainforest": "Tropical"}


def coherent_ci(d):
    return CI_Z * np.sqrt(sum(d[c] ** 2 for c in S_COLS))


def pooled(df, keys):
    if keys:
        g = df.groupby(keys).agg(area_Mha=("area_Mha", "sum"),
                                 flux_PgC_yr=("flux_mean_PgC_yr", "sum"),
                                 **{c: (c, "sum") for c in S_COLS}).reset_index()
    else:
        g = pd.DataFrame({"area_Mha": [df["area_Mha"].sum()],
                          "flux_PgC_yr": [df["flux_mean_PgC_yr"].sum()],
                          **{c: [df[c].sum()] for c in S_COLS}})
    g["flux_ci90_PgC_yr"] = coherent_ci(g)
    g["rate_MgCha_yr"] = g["flux_PgC_yr"] / g["area_Mha"] * 1e3
    g["rate_ci90_MgCha_yr"] = g["flux_ci90_PgC_yr"] / g["area_Mha"] * 1e3
    return g.drop(columns=S_COLS)


def main():
    df = pd.read_csv(CSV_ECO)
    df["zone"] = df["ecoregion"].map(ZONE_OF)
    df = df.dropna(subset=["zone"]).copy()
    df["age_group"] = df["age_class"].map(AGE_GROUP)

    tables = {
        "zone_x_age": pooled(df, ["zone", "age_class"]),
        "by_age": pooled(df, ["age_class"]),
        "by_zone": pooled(df, ["zone"]),
        "global": pooled(df, []),
        "age_coarse": pooled(df, ["age_group"]),
    }
    pd.options.display.float_format = "{:.3f}".format
    tidy = []
    for name, t in tables.items():
        print(f"\n=== {name} ===")
        print(t.to_string(index=False))
        t = t.copy(); t.insert(0, "breakdown", name); tidy.append(t)

    g = tables["global"].iloc[0]
    print(f"\nGlobal: {g['flux_PgC_yr']:.2f} ± {g['flux_ci90_PgC_yr']:.2f} Pg C yr-1 "
          f"over {g['area_Mha'] / 1e3:.2f} billion ha (GEZ x continent coverage)")
    pd.concat(tidy, ignore_index=True).to_csv(OUT_CSV, index=False)
    print("saved", OUT_CSV)


if __name__ == "__main__":
    main()
