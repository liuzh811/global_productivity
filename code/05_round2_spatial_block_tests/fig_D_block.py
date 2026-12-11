#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""SI figure: spatial-block test of source D. (a-c) distribution of the relative change of the
growth rate per variant and age class; (d) map of the change in the 20-100 yr rate when all plots
are removed; (e) cells that lose a valid curve without plots."""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import geopandas as gpd

ROOT = "/home/ubuntu/codes/secondforest_ms/round2"; OUT = os.path.join(ROOT, "out", "D_block")
FIG = os.path.join(ROOT, "out", "figs"); os.makedirs(FIG, exist_ok=True)
C = {"D_random": "#2a78d6", "D_block1": "#eb6834", "D_nofield": "#1baf7a"}
LAB = {"D_random": "random 75% subsample (paper's D)", "D_block1": "leave-one-1° block out", "D_nofield": "all plots removed"}
MET = [("d_G_0_20", "0–20 yr"), ("d_G_20_100", "20–100 yr"), ("d_G_100_300", ">100 yr")]
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8a8984",
                     "axes.labelcolor": "#0b0b0b", "xtick.color": "#52514e", "ytick.color": "#52514e", "axes.titleweight": "bold"})

cells = pd.read_csv(os.path.join(OUT, "D_block_cells.csv"))
fig = plt.figure(figsize=(7.2, 6.4))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.1], width_ratios=[1, 1, 1], hspace=0.45, wspace=0.45)
for j, (mt, lab) in enumerate(MET):
    ax = fig.add_subplot(gs[0, j])
    data = [cells.loc[cells.scen == s, mt].dropna().clip(-100, 150).values for s in C]
    bp = ax.boxplot(data, whis=(10, 90), showfliers=False, widths=0.55, patch_artist=True, medianprops=dict(color="#0b0b0b", lw=1.2))
    for patch, s in zip(bp["boxes"], C):
        patch.set(facecolor=C[s], alpha=0.85, edgecolor="none")
    for k in ("whiskers", "caps"):
        for l in bp[k]: l.set(color="#52514e", lw=1)
    ax.axhline(0, color="#8a8984", lw=0.8, ls=":")
    ax.set_xticks([1, 2, 3]); ax.set_xticklabels(["random", "block", "no plots"])
    ax.set_title(f"({'abc'[j]}) growth rate {lab}", loc="left", fontsize=8)
    if j == 0: ax.set_ylabel("change vs baseline fit (%)")
    ax.grid(axis="y", color="#e6e5e0", lw=0.6); ax.set_axisbelow(True)
# (d) map: no-plots change in 20-100 yr rate
ax = fig.add_subplot(gs[1, :2])
g = gpd.read_file(os.path.join(ROOT, "data", "1d_grid", "grid_world_1.shp")); g["id"] = g.id.astype(int)
cen = g.set_index("id").geometry.centroid
nf = cells[cells.scen == "D_nofield"].set_index("id")["d_G_20_100"].dropna()
x = cen.loc[nf.index].x.values; y = cen.loc[nf.index].y.values
world = gpd.read_file(os.path.join(ROOT, "data", "continent", "continent_simplified.shp"))
world.plot(ax=ax, color="#f0efec", edgecolor="#d6d5cf", lw=0.3)
sc = ax.scatter(x, y, c=nf.clip(-50, 50).values, cmap="RdBu", vmin=-50, vmax=50, s=6, marker="s", linewidths=0)
ax.set_xlim(-170, 180); ax.set_ylim(-50, 75); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
for s in ax.spines.values(): s.set_visible(False)
ax.set_title("(d) 20–100 yr rate, all plots removed", loc="left", fontsize=8)
cb = fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.05, pad=0.02, aspect=40)
cb.set_label("change (%)", fontsize=7); cb.ax.tick_params(labelsize=7)
# (e) valid-fit loss without plots, by zone
ax = fig.add_subplot(gs[1, 2])
base = pd.read_csv(os.path.join(OUT, "baseline_all.csv")); strata = pd.read_csv(
    "/home/ubuntu/codes/results_uncertainty_A_D/uncertainty_A_E_by_biome_continent_age/tables/grid_1d_biome_continent_assignment.csv")
zone_of = lambda b: next((z for z in ("Boreal", "Temperate", "Subtropical", "Tropical") if str(b).startswith(z)), "Other")
base = base.merge(strata, on="id", how="left"); base["zone"] = base.biome_name.map(zone_of)
withp = base[base.n_field > 0]
nfall = pd.read_csv(os.path.join(OUT, "D_nofield_all.csv"))
bad = pd.read_csv(os.path.join(ROOT, "data", "bad_ids.csv")).id.tolist()
ok = nfall[(nfall.status == "success") & (nfall.R_square > 0.5) & (nfall.fit_k > 0) & (nfall.fit_k < 0.5) & (nfall.fit_m > 0) & (nfall.fit_m < 10) & ~nfall.id.isin(bad)].id
zones = ["Boreal", "Temperate", "Subtropical", "Tropical", "Other"]
tot = withp.groupby("zone").id.nunique().reindex(zones).fillna(0)
lost = withp[~withp.id.isin(ok)].groupby("zone").id.nunique().reindex(zones).fillna(0)
pct = 100 * lost / tot.replace(0, np.nan)
ax.barh(range(len(zones)), pct.values, color="#1baf7a", height=0.6)
for i, (p, n) in enumerate(zip(pct.values, tot.values)):
    ax.text(p + 1, i, f"{p:.0f}% of {int(n)}", va="center", fontsize=7, color="#52514e")
ax.set_yticks(range(len(zones))); ax.set_yticklabels(zones); ax.invert_yaxis(); ax.set_xlim(0, 60)
ax.set_xlabel("cells losing a valid curve (%)"); ax.set_title("(e) fits that fail without plots", loc="left", fontsize=8)
ax.grid(axis="x", color="#e6e5e0", lw=0.6); ax.set_axisbelow(True)
fig.savefig(os.path.join(FIG, "FigS_D_block_test.png"), dpi=300, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "FigS_D_block_test.pdf"), bbox_inches="tight")
print("saved")
