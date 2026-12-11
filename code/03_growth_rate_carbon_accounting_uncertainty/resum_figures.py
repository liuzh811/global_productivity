#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
resum_figures.py -- regenerate the manuscript figures that depend on the uncertainty
engine (resum_engine.py), from tmp_resum_uncertainty/<tag>/.

Conventions (decisions of 2026-10-26):
  * totals in text / bars / donut : +/- 1 sigma (full_corr rule); the 90 % CI is 1.645 sigma
  * per-pixel maps (S13, S15)     : relative 90 % CI (1.645 sd / mean, %) as the captions say

Figures written to tmp_resum_uncertainty/<tag>/figs/:
  fig2_flux_mean_map.png                 Fig. 2 map      (2020 AGC accumulation rate, MgC/ha/yr)
  fig2_flux_latitude.png                 Fig. 2 profile  (mean rate with 1-sigma band)
  fig2_flux_donut.png                    Fig. 2 inset    (PgC/yr by zone x age class)
  flux_total_by_zone_ageclass.png        zone x age totals with 1-sigma bars
  S13_flux_relative_uncertainty_map.png  Fig. S13
  S14_variance_share_by_zone.png         Fig. S14 (age vs growth-curve share, by zone + global)
  variance_decomp_zone_ageclass.png      Fig. S14 companion (4 sources, zone x age)
  S15_current_relative_uncertainty_map.png, S15_unrealized_relative_uncertainty_map.png
  c459_age_localization.png              where the age term lives (cumulative, by stand age)
Usage: python resum_figures.py A_to_E
"""
import os, sys, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
from matplotlib.patches import Wedge, Patch
import matplotlib.colors as mcolors
import rasterio
from rasterio.enums import Resampling
import cartopy.crs as ccrs
import cartopy.feature as cfeature

CI_Z = 1.645
AGE_LABELS = ["0-20", "21-50", "51-100", ">100"]
AGE_COLORS = {"0-20": "#1a9850", "21-50": "#91cf60", "51-100": "#fdae61", ">100": "#d73027"}
ZONES = ["Boreal", "Temperate", "Subtropical", "Tropical"]
S_COLS = ["S_age_PgC", "S_A_PgC", "S_k_PgC", "S_m_PgC"]
SRC = ["age", "A", "k", "m"]
SRC_COL = {"age": "#d73027", "A": "#4575b4", "k": "#fee090", "m": "#91bfdb"}
SRC_LAB = {"age": "Forest age", "A": "A (asymptote)", "k": "k (rate)", "m": "m (shape)"}
FONT_BASE = 14
mpl.rcParams.update({"font.size": FONT_BASE, "axes.titlesize": FONT_BASE + 1, "axes.labelsize": FONT_BASE,
                     "xtick.labelsize": FONT_BASE - 2, "ytick.labelsize": FONT_BASE - 2,
                     "legend.fontsize": FONT_BASE - 2, "legend.title_fontsize": FONT_BASE - 1})


def coarse(path, factor=10):
    """area-average the 1-km raster to ~10 km, nodata-aware; returns (array, extent)."""
    with rasterio.open(path) as src:
        H, W = src.height, src.width
        a = src.read(1, out_shape=(H // factor, W // factor), resampling=Resampling.average, masked=True)
        b = src.bounds
    return np.ma.filled(a.astype(np.float64), np.nan), [b.left, b.right, b.bottom, b.top]


def coherent_sd(df):
    return np.sqrt(sum(df[c] ** 2 for c in S_COLS))


def world_map(arr, extent, cmap, norm, title, cbar_label, fname, ticks=None, extend="max"):
    fig, ax = plt.subplots(figsize=(10, 5.5), subplot_kw={"projection": ccrs.PlateCarree()})
    im = ax.imshow(arr, origin="upper", extent=extent, transform=ccrs.PlateCarree(), cmap=cmap, norm=norm,
                   interpolation="nearest")
    ax.add_feature(cfeature.COASTLINE, linewidth=0.3); ax.set_global()
    ax.set_title(title, fontsize=13); ax.set_xticks([]); ax.set_yticks([])
    cb = plt.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.04, extend=extend, ticks=ticks)
    cb.set_label(cbar_label)
    plt.tight_layout(); plt.savefig(fname, dpi=200, bbox_inches="tight"); plt.close(fig); print("saved", fname)


def main(tag):
    out = os.path.join("tmp_resum_uncertainty", tag); fig_dir = os.path.join(out, "figs"); ras = os.path.join(out, "rasters")
    os.makedirs(fig_dir, exist_ok=True)
    summ = pd.read_csv(os.path.join(out, "summary.csv"))
    fc = summ[summ.rule == "full_corr"].set_index("quantity")
    g_flux, g_sd = fc.loc["flux_2020", "total_PgC"], fc.loc["flux_2020", "sd_PgC"]

    # ---------------- Fig. 2 map + S13 ----------------
    mean, ext = coarse(os.path.join(ras, "flux_2020_mean.tif"))
    sd, _ = coarse(os.path.join(ras, "flux_2020_sd.tif"))
    bm = np.round(np.arange(0, 1.75 + 1e-9, 0.05), 2)
    cmap = plt.get_cmap("YlGnBu", len(bm))
    world_map(mean, ext, cmap, BoundaryNorm(bm, ncolors=cmap.N, extend="max"),
              "AGC accumulation rate 2020 (mean)", "MgC ha$^{-1}$ yr$^{-1}$",
              os.path.join(fig_dir, "fig2_flux_mean_map.png"), ticks=np.arange(0, 1.76, 0.25))
    rel = np.where(mean > 0.01, 100 * CI_Z * sd / mean, np.nan)
    bc = np.arange(0, 100 + 1e-9, 10)
    cmap = plt.get_cmap("magma", len(bc))
    world_map(rel, ext, cmap, BoundaryNorm(bc, ncolors=cmap.N, extend="max"),
              "2020 AGC accumulation: relative uncertainty (90% CI / mean)", "%",
              os.path.join(fig_dir, "S13_flux_relative_uncertainty_map.png"), ticks=np.arange(0, 101, 20))

    # ---------------- Fig. 2 latitude profile (1-sigma band) ----------------
    lat_df = pd.read_csv(os.path.join(out, "flux_by_latitude_ageclass.csv"))
    g = lat_df.groupby("lat_band").agg(area=("area_Mha", "sum"), flux=("flux_mean_PgC_yr", "sum"),
                                       **{c: (c, "sum") for c in S_COLS}).reset_index().sort_values("lat_band")
    rate = g["flux"].values / g["area"].values * 1e3; rsd = coherent_sd(g).values / g["area"].values * 1e3
    fig, ax = plt.subplots(figsize=(11, 6))
    ax.fill_between(g["lat_band"], np.clip(rate - rsd, 0, None), rate + rsd, color="#1a9850", alpha=0.2, lw=0)
    ax.plot(g["lat_band"], rate, color="#1a9850", lw=2.2, label="Mean rate (±1 SD, source-coherent)")
    ax.set_xlabel("Latitude (deg)"); ax.set_ylabel("AGC accumulation rate (MgC ha$^{-1}$ yr$^{-1}$)")
    ax.grid(True, ls="--", alpha=0.3); ax.margins(x=0); ax.set_ylim(bottom=0); ax.legend()
    plt.tight_layout(); p = os.path.join(fig_dir, "fig2_flux_latitude.png"); plt.savefig(p, dpi=200, bbox_inches="tight"); plt.close(fig); print("saved", p)

    # ---------------- Fig. 2 donut ----------------
    eco = pd.read_csv(os.path.join(out, "flux_by_ecoregion_continent_ageclass.csv"))
    eco["zone"] = eco["ecoregion"].str.split().str[0]
    donut(eco, g_flux, g_sd, os.path.join(fig_dir, "fig2_flux_donut.png"))

    # ---------------- zone x age bars (1-sigma) ----------------
    za = pd.read_csv(os.path.join(out, "by_zone_ageclass.csv"))
    zf = za[za.quantity == "flux_2020"]
    x = np.arange(len(ZONES)); w = 0.2
    fig, ax = plt.subplots(figsize=(11, 6))
    for i, age in enumerate(AGE_LABELS):
        sub = zf[zf.age_class == age].set_index("zone")
        flux = np.array([sub.loc[z, "mean_PgC"] if z in sub.index else 0 for z in ZONES])
        err = np.array([sub.loc[z, "sd_PgC"] if z in sub.index else 0 for z in ZONES])
        ax.bar(x + (i - 1.5) * w, flux, width=w, color=AGE_COLORS[age], label=age, yerr=err,
               error_kw=dict(elinewidth=1.0, capsize=3, alpha=0.8))
    ax.set_xticks(x); ax.set_xticklabels(ZONES); ax.set_ylabel("2020 AGC accumulation (PgC yr$^{-1}$)")
    ax.set_title("2020 AGC accumulation by climate zone and age class (±1 SD, source-coherent)")
    ax.grid(True, axis="y", ls="--", alpha=0.3); ax.legend(title="Age class (yr)")
    plt.tight_layout(); p = os.path.join(fig_dir, "flux_total_by_zone_ageclass.png"); plt.savefig(p, dpi=200, bbox_inches="tight"); plt.close(fig); print("saved", p)

    # ---------------- S14: age vs growth share by zone (+ global) ----------------
    bz = pd.read_csv(os.path.join(out, "by_zone.csv"))
    MET = [("current_stock", "Current AGC stock"), ("unrealized_max", "Max unrealized AGC"), ("flux_2020", "2020 AGC accumulation")]
    fig, axes = plt.subplots(1, 3, figsize=(16, 5), sharey=True)
    for ax, (q, lab) in zip(axes, MET):
        sub = bz[bz.quantity == q].set_index("zone")
        shares = [sub.loc[z, "share_age_pct"] for z in ZONES] + [fc.loc[q, "share_age_pct"]]
        names = ZONES + ["Global"]
        xx = np.arange(len(names))
        ax.bar(xx, shares, color=SRC_COL["age"], label="Forest age")
        ax.bar(xx, 100 - np.array(shares), bottom=shares, color=SRC_COL["A"], label="Growth curve (A, k, m)")
        for xi, s in zip(xx, shares):
            ax.text(xi, 50, f"{s:.0f}%", ha="center", va="center", color="white", fontsize=11, fontweight="bold")
        ax.set_xticks(xx); ax.set_xticklabels(names, rotation=25, ha="right"); ax.set_title(lab); ax.set_ylim(0, 100)
        ax.grid(True, axis="y", ls="--", alpha=0.3)
    axes[0].set_ylabel("Variance share (%)"); axes[0].legend(loc="lower left", frameon=True, fontsize=10)
    fig.suptitle(f"Forest-age vs growth-curve share of uncertainty variance ({tag}, source-coherent rule)", y=1.02)
    plt.tight_layout(); p = os.path.join(fig_dir, "S14_variance_share_by_zone.png"); plt.savefig(p, dpi=200, bbox_inches="tight"); plt.close(fig); print("saved", p)

    # 4-source companion (cell-184 style, zone x age)
    vd = pd.read_csv(os.path.join(out, "variance_decomp_by_zone_ageclass.csv"))
    v = {s: vd[f"S_{s}_PgC"] ** 2 for s in SRC}; tot = sum(v.values()).replace(0, 1)
    for s in SRC:
        vd[f"share_{s}"] = v[s] / tot
    METK = [("current", "Current"), ("unrealized", "Max unrealized"), ("flux", "2020 accumulation")]
    fig, axes = plt.subplots(len(METK), len(AGE_LABELS), figsize=(18, 12), sharey=True)
    for ri, (mk, mlab) in enumerate(METK):
        for ci, age in enumerate(AGE_LABELS):
            ax = axes[ri, ci]; sub = vd[(vd.age_class == age) & (vd.metric == mk)].set_index("zone")
            zs = [z for z in ZONES if z in sub.index]; xx = np.arange(len(zs)); bottom = np.zeros(len(zs))
            for s in SRC:
                h = np.array([100 * sub.loc[z, f"share_{s}"] for z in zs])
                ax.bar(xx, h, bottom=bottom, color=SRC_COL[s], width=0.8, edgecolor="white", linewidth=0.3); bottom += h
            ax.set_title(f"{mlab} | {age} yr"); ax.set_ylim(0, 100); ax.set_xticks(xx); ax.set_xticklabels(zs, rotation=25, ha="right")
            ax.grid(True, axis="y", ls="--", alpha=0.3)
            if ci == 0:
                ax.set_ylabel("Variance share (%)")
    fig.legend(handles=[Patch(facecolor=SRC_COL[s], label=SRC_LAB[s]) for s in SRC], title="Uncertainty source",
               loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.03))
    plt.tight_layout(); p = os.path.join(fig_dir, "variance_decomp_zone_ageclass.png"); plt.savefig(p, dpi=200, bbox_inches="tight"); plt.close(fig); print("saved", p)

    # ---------------- S15 maps ----------------
    for q, lab in (("current_stock", "Current AGC stock"), ("unrealized_max", "Max unrealized AGC")):
        mean, ext = coarse(os.path.join(ras, f"{q}_mean.tif")); sd, _ = coarse(os.path.join(ras, f"{q}_sd.tif"))
        rel = np.where(mean > 1, 100 * CI_Z * sd / mean, np.nan)
        bc = np.arange(0, 100 + 1e-9, 10); cmap = plt.get_cmap("magma", len(bc))
        world_map(rel, ext, cmap, BoundaryNorm(bc, ncolors=cmap.N, extend="max"),
                  f"{lab}: relative uncertainty (90% CI / mean)", "%",
                  os.path.join(fig_dir, f"S15_{q.split('_')[0]}_relative_uncertainty_map.png"), ticks=np.arange(0, 101, 20))

    # ---------------- C459: where the age term lives ----------------
    z = np.load(os.path.join(out, "age_localization.npz"))
    qs = [str(x) for x in z["quantities"]]
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
    for ax, (q, lab) in zip(axes, [("current_stock", "Current stock"), ("flux_2020", "2020 accumulation"), ("unrealized_max", "Max unrealized")]):
        i = qs.index(q); age = np.arange(z["fine_abs"].shape[1])
        for arr, l, stl in ((z["fine_abs"][i], "coherent (|c|)", "-"), (z["fine_sq"][i], "independent (c²)", "--")):
            cum = 100 * np.cumsum(arr) / max(arr.sum(), 1e-300); ax.plot(age, cum, stl, lw=1.8, label=l)
        cum = 100 * np.cumsum(z["fine_abs"][i]) / max(z["fine_abs"][i].sum(), 1e-300)
        for xv in (30, 100):
            ax.axvline(xv, color="0.6", lw=0.8, ls=":")
            ax.annotate(f"{cum[xv-1]:.0f}% below {xv} yr", xy=(xv, cum[xv - 1]), xytext=(xv + 12, min(cum[xv - 1] - 8, 80)), fontsize=9,
                        arrowprops=dict(arrowstyle="-", color="0.5", lw=0.7))
        ax.set(xlim=(0, 300), ylim=(0, 102), xlabel="stand age (yr)", ylabel="cumulative age contribution (%)", title=lab)
        ax.grid(True, ls="--", alpha=0.3)
    axes[0].legend(frameon=False, fontsize=9, loc="lower right")
    plt.tight_layout(); p = os.path.join(fig_dir, "c459_age_localization.png"); plt.savefig(p, dpi=200, bbox_inches="tight"); plt.close(fig); print("saved", p)


def donut(df, g_total, g_sd, fname):
    zone_order = ["Boreal", "Subtropical", "Temperate", "Tropical"]
    plot_df = df[df.zone.isin(zone_order)].copy(); plot_df["PgC"] = plot_df["flux_mean_PgC_yr"].clip(lower=0)
    inner = plot_df.groupby("zone")["PgC"].sum().reindex(zone_order).fillna(0).reset_index()
    inner = inner[inner.PgC > 0].reset_index(drop=True)
    inner["frac"] = inner.PgC / inner.PgC.sum(); inner["end"] = inner.frac.cumsum() * 2 * np.pi
    inner["start"] = inner.end.shift(1, fill_value=0); inner["mid"] = (inner.start + inner.end) / 2
    outer = plot_df.groupby(["zone", "age_class"])["PgC"].sum().reset_index()
    outer = outer[outer.PgC > 0]
    outer["zone"] = pd.Categorical(outer.zone, zone_order, ordered=True)
    outer["age_class"] = pd.Categorical(outer.age_class, AGE_LABELS, ordered=True)
    outer = outer.sort_values(["zone", "age_class"]).reset_index(drop=True)
    outer = outer.merge(inner[["zone", "start", "end"]].rename(columns={"start": "zs", "end": "ze"}), on="zone")
    outer["fw"] = outer.groupby("zone", observed=True)["PgC"].transform(lambda x: x / x.sum())
    outer["cw"] = outer.groupby("zone", observed=True)["fw"].cumsum()
    outer["end"] = outer.zs + outer.cw * (outer.ze - outer.zs)
    outer["start"] = outer.groupby("zone", observed=True)["end"].shift(1); outer["start"] = outer.start.fillna(outer.zs)
    outer["mid"] = (outer.start + outer.end) / 2
    zcol = {"Boreal": "#8AB7C7", "Temperate": "#F1D39B", "Subtropical": "#D9B1A6", "Tropical": "#A7C8A9"}
    def lighten(c, amt):
        c = np.array(mcolors.to_rgb(c)); return tuple(np.clip(c + (1 - c) * amt, 0, 1))
    outer["age_num"] = outer.age_class.cat.codes + 1
    outer["n_ages"] = outer.groupby("zone", observed=True)["age_class"].transform("nunique")
    outer["amt"] = 0.5 - (outer.age_num - 1) / (outer.n_ages - 1).replace(0, 1) * 0.7
    r0i, r1i, r0o, r1o = 0.35, 0.62, 0.66, 1.00
    fig, ax = plt.subplots(figsize=(6, 6)); ax.set_aspect("equal")
    for _, r in inner.iterrows():
        ax.add_patch(Wedge((0, 0), r1i, np.degrees(r.start), np.degrees(r.end), width=r1i - r0i, facecolor=zcol[r.zone], edgecolor="white", linewidth=2))
        rr = (r0i + r1i) / 2; ax.text(rr * np.cos(r.mid), rr * np.sin(r.mid), f"({r.PgC:.2f})", ha="center", va="center", fontsize=13, fontweight="bold", color="#333333")
    for _, r in outer.iterrows():
        ax.add_patch(Wedge((0, 0), r1o, np.degrees(r.start), np.degrees(r.end), width=r1o - r0o, facecolor=lighten(zcol[str(r.zone)], r.amt), edgecolor="white", linewidth=2))
        if r.PgC > 0.015:
            rr = r1o + 0.12; ax.text(rr * np.cos(r.mid), rr * np.sin(r.mid), f"({r.PgC:.2f})", ha="center", va="center", fontsize=13)
    ax.text(0, 0.05, "Global", ha="center", va="center", fontsize=20, fontweight="bold")
    ax.text(0, -0.08, f"({g_total:.2f} ± {g_sd:.2f})", ha="center", va="center", fontsize=15, fontweight="bold", color="#333333")
    ax.text(0, -0.22, f"zones sum {inner.PgC.sum():.2f}", ha="center", va="center", fontsize=9, color="#777777")
    ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3); ax.axis("off")
    plt.tight_layout(); plt.savefig(fname, dpi=300, bbox_inches="tight"); plt.close(fig); print("saved", fname)


if __name__ == "__main__":
    os.chdir(os.path.expanduser("~/codes"))
    main(sys.argv[1] if len(sys.argv) > 1 else "A_to_E")
