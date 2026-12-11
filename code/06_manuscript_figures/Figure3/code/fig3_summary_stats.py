#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 3 - summary statistics of the current (2020) AGC stock and the maximum
unrealized AGC potential quoted in the Results, in five breakdowns:
  (1) climate zone x age class
  (2) by age class (summed across zones)
  (3) by climate zone (summed across age classes)
  (4) global total
  (5) coarse split: <=100 vs >100 years

Input  : data/carbon_by_biome_continent_ageclass.csv
Output : output/fig3_summary_stats.csv (tidy) + printed tables

Uncertainty across pooled groups:
  CI_AGG = "linear"     -> sum of sd_sys (fully spatially correlated; conservative). DEFAULT
  CI_AGG = "quadrature" -> sqrt of sum of squares (groups independent; lower bound)
The global headline CI (source-coherent, from the pixel-level calculation) lies
between these two; it is stored in data/global_totals.csv.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE.parent / "data"
OUT_DIR = HERE.parent / "output"
OUT_DIR.mkdir(exist_ok=True)

CSV = DATA_DIR / "carbon_by_biome_continent_ageclass.csv"
OUT_CSV = OUT_DIR / "fig3_summary_stats.csv"
CI_Z = 1.645
CI_AGG = "linear"          # "linear" (default) or "quadrature"

METRICS = ["current_2020", "unrealized_max"]
TITLES = {"current_2020": "Current AGC stock (2020)",
          "unrealized_max": "Maximum unrealized AGC potential"}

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


def sd_reduce(s):
    s = np.asarray(s, float)
    return float(s.sum()) if CI_AGG == "linear" else float(np.sqrt(np.square(s).sum()))


def _agg(sub, keys):
    if keys:
        g = sub.groupby(keys).agg(mean_PgC=("mean_PgC", "sum"),
                                  sd_PgC=("sd_sys_PgC", sd_reduce)).reset_index()
    else:
        g = pd.DataFrame({"mean_PgC": [sub["mean_PgC"].sum()],
                          "sd_PgC": [sd_reduce(sub["sd_sys_PgC"])]})
    g["ci90_PgC"] = CI_Z * g["sd_PgC"]
    return g


def summarize(df, metric):
    sub = df[df["metric"] == metric].copy()
    sub["zone"] = sub["gez_name"].map(ZONE_OF)
    sub = sub.dropna(subset=["zone"])
    sub["age_group"] = sub["age_class"].map(AGE_GROUP)
    rows = []

    def push(breakdown, g, zcol=None, acol=None):
        for _, r in g.iterrows():
            rows.append({"metric": metric, "breakdown": breakdown,
                         "zone": r[zcol] if zcol else "All",
                         "age_class": r[acol] if acol else "All",
                         "mean_PgC": round(r["mean_PgC"], 4),
                         "sd_PgC": round(r["sd_PgC"], 4),
                         "ci90_PgC": round(r["ci90_PgC"], 4)})

    push("zone_x_age", _agg(sub, ["zone", "age_class"]), "zone", "age_class")
    push("by_age", _agg(sub, ["age_class"]), None, "age_class")
    push("by_zone", _agg(sub, ["zone"]), "zone", None)
    push("global", _agg(sub, []), None, None)
    push("age_coarse", _agg(sub, ["age_group"]), None, "age_group")
    return rows


def print_metric(tidy, metric):
    t = tidy[tidy["metric"] == metric]
    print("\n" + "=" * 70)
    print(TITLES.get(metric, metric), f"   [CI_AGG={CI_AGG}, 90% CI]")
    print("=" * 70)

    def show(label, sel, cols):
        d = sel.copy()
        d["value"] = d.apply(lambda r: f"{r['mean_PgC']:.2f} +- {r['ci90_PgC']:.2f}", axis=1)
        print(f"\n({label})")
        print(d[cols + ["value"]].to_string(index=False))

    z = t[t["breakdown"] == "zone_x_age"]
    piv = z.pivot(index="zone", columns="age_class", values="mean_PgC").reindex(index=ZONES, columns=AGE_LABELS)
    pci = z.pivot(index="zone", columns="age_class", values="ci90_PgC").reindex(index=ZONES, columns=AGE_LABELS)
    print("\n(1) zone x age   mean_PgC  (+- 90% CI)")
    for zn in ZONES:
        cells = "  ".join(f"{a}: {piv.loc[zn, a]:.2f}+-{pci.loc[zn, a]:.2f}" for a in AGE_LABELS)
        print(f"  {zn:12s} {cells}")
    show("2) by age class", t[t["breakdown"] == "by_age"], ["age_class"])
    show("3) by climate zone", t[t["breakdown"] == "by_zone"], ["zone"])
    show("4) global total", t[t["breakdown"] == "global"], [])
    show("5) coarse age split", t[t["breakdown"] == "age_coarse"], ["age_class"])


def main():
    df = pd.read_csv(CSV)
    all_rows = []
    for met in METRICS:
        all_rows += summarize(df, met)
    tidy = pd.DataFrame(all_rows)
    tidy.to_csv(OUT_CSV, index=False)
    for met in METRICS:
        print_metric(tidy, met)
    print("\nsaved", OUT_CSV)


if __name__ == "__main__":
    main()
