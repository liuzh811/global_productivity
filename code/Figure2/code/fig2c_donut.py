#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 2c (inset) - Concentric donut of 2020 AGC accumulation (Pg C yr-1):
inner ring = climate zone, outer ring = forest-age class within each zone.

Inputs : data/growthrate_2020_by_ecoregion_continent_ageclass.csv
           columns ecoregion (FAO GEZ name), continent, age_class, area_Mha,
           flux_mean_PgC_yr, S_age_PgC, S_A_PgC, S_k_PgC, S_m_PgC, ...
         data/global_totals.csv
           global headline value printed in the donut centre
           (metric = agc_accumulation_2020)
Output : output/fig2c_agc_accumulation_2020_donut.png

The centre label is the global total from the pixel-level calculation (all
forest pixels). The script also prints the total re-summed from this CSV as a
cross-check; that sum covers only pixels inside the GEZ x continent polygons,
so it can be marginally lower.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge
import matplotlib.colors as mcolors

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE.parent / "data"
OUT_DIR = HERE.parent / "output"
OUT_DIR.mkdir(exist_ok=True)

CSV = DATA_DIR / "growthrate_2020_by_ecoregion_continent_ageclass.csv"
TOTALS = DATA_DIR / "global_totals.csv"
FIG = OUT_DIR / "fig2c_agc_accumulation_2020_donut.png"
VALUE = "flux_mean_PgC_yr"
S_COLS = ["S_age_PgC", "S_A_PgC", "S_k_PgC", "S_m_PgC"]
CI_Z = 1.645

# Climate-zone grouping of FAO GEZ classes
biome_groups = {
    "Boreal coniferous forest": "Boreal", "Boreal mountain system": "Boreal",
    "Boreal tundra woodland": "Boreal", "Polar": "Boreal",
    "Subtropical dry forest": "Subtropical", "Subtropical humid forest": "Subtropical",
    "Subtropical mountain system": "Subtropical", "Subtropical steppe": "Subtropical",
    "Subtropical desert": "Subtropical",
    "Temperate continental forest": "Temperate", "Temperate mountain system": "Temperate",
    "Temperate oceanic forest": "Temperate", "Temperate desert": "Temperate",
    "Temperate steppe": "Temperate",
    "Tropical dry forest": "Tropical", "Tropical moist forest": "Tropical",
    "Tropical mountain system": "Tropical", "Tropical rainforest": "Tropical",
    "Tropical desert": "Tropical", "Tropical shrubland": "Tropical"}
biome_order = ["Boreal", "Subtropical", "Temperate", "Tropical"]
age_order = ["0-20", "21-50", "51-100", ">100"]
biome_colors = {"Boreal": "#8AB7C7", "Temperate": "#F1D39B",
                "Subtropical": "#D9B1A6", "Tropical": "#A7C8A9"}


def lighten_color(color, amount):
    c = np.array(mcolors.to_rgb(color)); white = np.array([1, 1, 1])
    return tuple(np.clip(c + (white - c) * amount, 0, 1))


def centre_label():
    t = pd.read_csv(TOTALS).set_index("metric")
    r = t.loc["agc_accumulation_2020"]
    return f"({r['mean']:.2f} ± {r['ci90']:.2f})"


def main():
    dat_df = pd.read_csv(CSV).rename(columns={"ecoregion": "gez_name"})
    dat_df["biome_group"] = dat_df["gez_name"].map(biome_groups)

    plot_df = dat_df[dat_df["biome_group"].notna() & dat_df["age_class"].notna()].copy()
    plot_df["carbon_PgC"] = plot_df[VALUE].clip(lower=0)

    # cross-check against the headline (source-coherent 90% CI from signed S_*)
    csv_total = plot_df["carbon_PgC"].sum()
    if all(c in plot_df.columns for c in S_COLS):
        csv_ci = CI_Z * np.sqrt(sum(plot_df[c].sum() ** 2 for c in S_COLS))
        print(f"CSV re-sum: {csv_total:.2f} ± {csv_ci:.2f} Pg C yr-1 (GEZ x continent coverage)")
    label = centre_label()
    print("centre label (global_totals.csv):", label)

    # Inner ring (zone)
    inner_df = plot_df.groupby("biome_group")["carbon_PgC"].sum().reset_index()
    inner_df.columns = ["biome_group", "PgC"]
    inner_df["biome_group"] = pd.Categorical(inner_df["biome_group"], categories=biome_order, ordered=True)
    inner_df = inner_df.sort_values("biome_group").reset_index(drop=True)
    inner_df["frac"] = inner_df["PgC"] / inner_df["PgC"].sum()
    inner_df["end"] = inner_df["frac"].cumsum() * 2 * np.pi
    inner_df["start"] = inner_df["end"].shift(1, fill_value=0)
    inner_df["mid_angle"] = (inner_df["start"] + inner_df["end"]) / 2

    # Outer ring (zone x age)
    outer_df = plot_df.groupby(["biome_group", "age_class"])["carbon_PgC"].sum().reset_index()
    outer_df.columns = ["biome_group", "age_class", "PgC"]
    outer_df = outer_df[outer_df["PgC"] > 0]
    outer_df["biome_group"] = pd.Categorical(outer_df["biome_group"], categories=biome_order, ordered=True)
    outer_df["age_class"] = pd.Categorical(outer_df["age_class"], categories=age_order, ordered=True)
    outer_df = outer_df.sort_values(["biome_group", "age_class"]).reset_index(drop=True)
    outer_df = outer_df.merge(
        inner_df[["biome_group", "start", "end"]].rename(columns={"start": "biome_start", "end": "biome_end"}),
        on="biome_group")
    outer_df["frac_within"] = outer_df.groupby("biome_group", observed=True)["PgC"].transform(lambda x: x / x.sum())
    outer_df["cum_within"] = outer_df.groupby("biome_group", observed=True)["frac_within"].cumsum()
    outer_df["biome_span"] = outer_df["biome_end"] - outer_df["biome_start"]
    outer_df["end"] = outer_df["biome_start"] + outer_df["cum_within"] * outer_df["biome_span"]
    outer_df["start"] = outer_df.groupby("biome_group", observed=True)["end"].shift(1)
    outer_df["start"] = outer_df["start"].fillna(outer_df["biome_start"])
    outer_df["mid_angle"] = (outer_df["start"] + outer_df["end"]) / 2

    # Colours: zone base colour, lightened by age class within the zone
    inner_df["color"] = inner_df["biome_group"].map(biome_colors)
    outer_df["age_num"] = outer_df["age_class"].cat.codes + 1
    outer_df["n_ages"] = outer_df.groupby("biome_group", observed=True)["age_class"].transform("nunique")
    denom = (outer_df["n_ages"] - 1).replace(0, 1)
    outer_df["lighten_amt"] = 0.5 - (outer_df["age_num"] - 1) / denom * 0.7
    outer_df["color"] = outer_df.apply(
        lambda r: lighten_color(biome_colors[r["biome_group"]], r["lighten_amt"]), axis=1)

    # Radii and labels
    r_inner0, r_inner1 = 0.35, 0.62
    r_outer0, r_outer1 = 0.66, 1.00
    inner_df["lx"] = (r_inner0 + r_inner1) / 2 * np.cos(inner_df["mid_angle"])
    inner_df["ly"] = (r_inner0 + r_inner1) / 2 * np.sin(inner_df["mid_angle"])
    inner_df["label"] = "(" + inner_df["PgC"].round(2).astype(str) + ")"
    outer_df["lx"] = (r_outer1 + 0.12) * np.cos(outer_df["mid_angle"])
    outer_df["ly"] = (r_outer1 + 0.12) * np.sin(outer_df["mid_angle"])
    outer_df["label"] = "(" + outer_df["PgC"].round(2).astype(str) + ")"

    fig, ax = plt.subplots(figsize=(6, 6)); ax.set_aspect("equal")
    for _, row in inner_df.iterrows():
        ax.add_patch(Wedge((0, 0), r_inner1, np.degrees(row["start"]), np.degrees(row["end"]),
                           width=r_inner1 - r_inner0, facecolor=row["color"],
                           edgecolor="white", linewidth=2))
    for _, row in outer_df.iterrows():
        ax.add_patch(Wedge((0, 0), r_outer1, np.degrees(row["start"]), np.degrees(row["end"]),
                           width=r_outer1 - r_outer0, facecolor=row["color"],
                           edgecolor="white", linewidth=2))
    for _, row in inner_df.iterrows():
        ax.text(row["lx"], row["ly"], row["label"], ha="center", va="center",
                fontsize=13, fontweight="bold", color="#333333")
    for _, row in outer_df[outer_df["PgC"] > 0.015].iterrows():
        ax.text(row["lx"], row["ly"], row["label"], ha="center", va="center", fontsize=13, color="black")

    ax.text(0, 0.05, "Global", ha="center", va="center", fontsize=20, fontweight="bold")
    ax.text(0, -0.08, label, ha="center", va="center", fontsize=15, fontweight="bold", color="#333333")
    ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3); ax.axis("off")
    plt.tight_layout()
    plt.savefig(FIG, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("saved", FIG)


if __name__ == "__main__":
    main()
