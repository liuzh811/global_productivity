#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 3a/3b (insets) - Concentric donuts of AGC (Pg C): inner ring = climate
zone, outer ring = forest-age class within each zone. One donut per metric:
  current_2020   -> current (2020) trajectory-implied AGC stock   (inset in 3a)
  unrealized_max -> maximum unrealized AGC potential               (inset in 3b)

Inputs : data/carbon_by_biome_continent_ageclass.csv
           columns gez_name, gez_abbrev, continent, age_class, metric,
           mean_PgC, sd_sys_PgC
         data/global_totals.csv
           global headline values printed in the donut centres
           (metric = current_2020, unrealized_max)
Outputs: output/fig3a_inset_donut_current_2020.png
         output/fig3b_inset_donut_unrealized_max.png

The centre labels are the global totals from the pixel-level calculation with
the source-coherent 90% CI. The script also prints a CSV re-sum for checking;
its CI uses the linear sum of per-group sd_sys (conservative), so it is wider
than the headline CI by construction.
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

CSV = DATA_DIR / "carbon_by_biome_continent_ageclass.csv"
TOTALS = DATA_DIR / "global_totals.csv"
CI_Z = 1.645
NDEC = 1                                  # label decimals (Pg C)

METRICS = [("current_2020", "Current AGC stock (2020)", "fig3a_inset_donut_current_2020.png"),
           ("unrealized_max", "Maximum unrealized AGC", "fig3b_inset_donut_unrealized_max.png")]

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


def make_donut(dat_df, totals, metric, title, fname):
    plot_df = dat_df[dat_df["metric"] == metric].copy()
    plot_df["biome_group"] = plot_df["gez_name"].map(biome_groups)
    plot_df = plot_df[plot_df["biome_group"].notna() & plot_df["age_class"].notna()].copy()
    plot_df["PgC"] = plot_df["mean_PgC"].clip(lower=0)

    global_total = plot_df["PgC"].sum()
    print(f"{metric}: CSV re-sum {global_total:.2f} ± {CI_Z * plot_df['sd_sys_PgC'].sum():.2f} Pg C "
          f"(linear sd_sys)")
    r = totals.loc[metric]
    center = f"({r['mean']:.2f} ± {r['ci90']:.2f})"
    print(f"{metric}: centre label (global_totals.csv) {center}")

    # Inner ring (zone)
    inner_df = plot_df.groupby("biome_group")["PgC"].sum().reset_index()
    inner_df["biome_group"] = pd.Categorical(inner_df["biome_group"], categories=biome_order, ordered=True)
    inner_df = inner_df.sort_values("biome_group").reset_index(drop=True)
    inner_df["frac"] = inner_df["PgC"] / inner_df["PgC"].sum()
    inner_df["end"] = inner_df["frac"].cumsum() * 2 * np.pi
    inner_df["start"] = inner_df["end"].shift(1, fill_value=0)
    inner_df["mid_angle"] = (inner_df["start"] + inner_df["end"]) / 2

    # Outer ring (zone x age)
    outer_df = plot_df.groupby(["biome_group", "age_class"])["PgC"].sum().reset_index()
    outer_df = outer_df[outer_df["PgC"] > 0]
    outer_df["biome_group"] = pd.Categorical(outer_df["biome_group"], categories=biome_order, ordered=True)
    outer_df["age_class"] = pd.Categorical(outer_df["age_class"], categories=age_order, ordered=True)
    outer_df = outer_df.sort_values(["biome_group", "age_class"]).reset_index(drop=True)
    outer_df = outer_df.merge(
        inner_df[["biome_group", "start", "end"]].rename(columns={"start": "bs", "end": "be"}),
        on="biome_group")
    outer_df["frac_within"] = outer_df.groupby("biome_group", observed=True)["PgC"].transform(lambda x: x / x.sum())
    outer_df["cum_within"] = outer_df.groupby("biome_group", observed=True)["frac_within"].cumsum()
    outer_df["end"] = outer_df["bs"] + outer_df["cum_within"] * (outer_df["be"] - outer_df["bs"])
    outer_df["start"] = outer_df.groupby("biome_group", observed=True)["end"].shift(1)
    outer_df["start"] = outer_df["start"].fillna(outer_df["bs"])
    outer_df["mid_angle"] = (outer_df["start"] + outer_df["end"]) / 2

    inner_df["color"] = inner_df["biome_group"].map(biome_colors)
    outer_df["age_num"] = outer_df["age_class"].cat.codes + 1
    outer_df["n_ages"] = outer_df.groupby("biome_group", observed=True)["age_class"].transform("nunique")
    denom = (outer_df["n_ages"] - 1).replace(0, 1)
    outer_df["lighten_amt"] = 0.5 - (outer_df["age_num"] - 1) / denom * 0.7
    outer_df["color"] = outer_df.apply(
        lambda r: lighten_color(biome_colors[r["biome_group"]], r["lighten_amt"]), axis=1)

    r_inner0, r_inner1 = 0.35, 0.62
    r_outer0, r_outer1 = 0.66, 1.00
    for d, rr in [(inner_df, (r_inner0 + r_inner1) / 2), (outer_df, r_outer1 + 0.12)]:
        d["lx"] = rr * np.cos(d["mid_angle"]); d["ly"] = rr * np.sin(d["mid_angle"])
        d["label"] = "(" + d["PgC"].round(NDEC).astype(str) + ")"

    fig, ax = plt.subplots(figsize=(6, 6)); ax.set_aspect("equal")
    for _, row in inner_df.iterrows():
        ax.add_patch(Wedge((0, 0), r_inner1, np.degrees(row["start"]), np.degrees(row["end"]),
                           width=r_inner1 - r_inner0, facecolor=row["color"], edgecolor="white", linewidth=2))
    for _, row in outer_df.iterrows():
        ax.add_patch(Wedge((0, 0), r_outer1, np.degrees(row["start"]), np.degrees(row["end"]),
                           width=r_outer1 - r_outer0, facecolor=row["color"], edgecolor="white", linewidth=2))
    for _, row in inner_df.iterrows():
        ax.text(row["lx"], row["ly"], row["label"], ha="center", va="center",
                fontsize=12, fontweight="bold", color="#333333")
    thr = global_total * 0.01
    for _, row in outer_df[outer_df["PgC"] > thr].iterrows():
        ax.text(row["lx"], row["ly"], row["label"], ha="center", va="center", fontsize=11, color="black")

    ax.text(0, 0.05, "Global", ha="center", va="center", fontsize=18, fontweight="bold")
    ax.text(0, -0.08, center, ha="center", va="center", fontsize=13, fontweight="bold", color="#333333")
    ax.set_title(title, fontsize=14, pad=14)
    ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3); ax.axis("off")
    plt.tight_layout()
    p = OUT_DIR / fname
    plt.savefig(p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("saved", p)


def main():
    dat_df = pd.read_csv(CSV)
    totals = pd.read_csv(TOTALS).set_index("metric")
    for met, title, fname in METRICS:
        make_donut(dat_df, totals, met, title, fname)


if __name__ == "__main__":
    main()
