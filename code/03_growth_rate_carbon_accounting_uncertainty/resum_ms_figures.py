#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
resum_ms_figures.py -- manuscript-layout composites from the A_to_E engine outputs.
Writes to tmp_resum_uncertainty/<tag>/figs_ms/:
  Fig2_composite.png   map + latitudinal profile (+-1 SD) + donut (PgC/yr by zone x age)
  Fig3_composite.png   (a) current stock, (b) max unrealized: map + latitude (PgC/deg, +-1 SD) + donut
  FigS11_composite.png original panel (a) + new panel (b) (totals vs IPCC, +-1 SD)
  FigS13.png           relative uncertainty (1 SD / mean, %) of the 2020 accumulation
  FigS14.png           age vs growth-curve variance share, zone x age class, current + unrealized
  FigS15.png           relative uncertainty (1 SD / mean, %) of current stock (a) and max unrealized (b)
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap
from matplotlib.patches import Wedge, Patch
import matplotlib.colors as mcolors
import cartopy.crs as ccrs, cartopy.feature as cfeature
from PIL import Image
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from resum_figures import coarse, S_COLS, AGE_LABELS, ZONES

ZCOL = {"Boreal": "#8AB7C7", "Temperate": "#F1D39B", "Subtropical": "#D9B1A6", "Tropical": "#A7C8A9"}
ZORDER = ["Tropical", "Temperate", "Subtropical", "Boreal"]
SRC_COL = {"age": "#d73027", "growth": "#4575b4"}
plt.rcParams.update({"font.size": 11})


def lighten(c, amt):
    c = np.array(mcolors.to_rgb(c)); return tuple(np.clip(c + (1 - c) * amt, 0, 1))


def donut_ax(ax, zdf, center_lab, fontsize=9):
    """zdf: columns zone, age_class, PgC (zone x age). Inner ring = zone, outer = age within zone."""
    inner = zdf.groupby("zone")["PgC"].sum().reindex(ZORDER).fillna(0).reset_index(); inner = inner[inner.PgC > 0]
    inner["end"] = (inner.PgC / inner.PgC.sum()).cumsum() * 360; inner["start"] = inner.end.shift(1, fill_value=0)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-1.45, 1.45); ax.set_ylim(-1.45, 1.45)
    for _, r in inner.iterrows():
        ax.add_patch(Wedge((0, 0), 0.62, r.start, r.end, width=0.27, facecolor=ZCOL[r.zone], edgecolor="white", lw=1.5))
        mid = np.radians((r.start + r.end) / 2); ax.text(0.485 * np.cos(mid), 0.485 * np.sin(mid), f"({r.PgC:.2f})" if r.PgC < 10 else f"({r.PgC:.1f})",
                                                         ha="center", va="center", fontsize=fontsize, color="#333")
        sub = zdf[zdf.zone == r.zone].set_index("age_class").reindex(AGE_LABELS).fillna(0)
        s0 = r.start; span = r.end - r.start; tot = sub.PgC.sum()
        for j, (ac, rr) in enumerate(sub.iterrows()):
            if rr.PgC <= 0: continue
            s1 = s0 + span * rr.PgC / tot
            ax.add_patch(Wedge((0, 0), 1.0, s0, s1, width=0.34, facecolor=lighten(ZCOL[r.zone], 0.55 - j * 0.23), edgecolor="white", lw=1.5))
            if rr.PgC / zdf.PgC.sum() > 0.012:
                mid = np.radians((s0 + s1) / 2); ax.text(1.17 * np.cos(mid), 1.17 * np.sin(mid), f"({rr.PgC:.2f})" if rr.PgC < 10 else f"({rr.PgC:.1f})",
                                                         ha="center", va="center", fontsize=fontsize - 1, color="#222")
            s0 = s1
    ax.text(0, 0.06, "Global", ha="center", va="center", fontsize=fontsize + 2, fontweight="bold")
    ax.text(0, -0.1, center_lab, ha="center", va="center", fontsize=fontsize, color="#333")


def legend_ax(ax):
    ax.axis("off")
    h = [Patch(facecolor=ZCOL[z], label=z) for z in ["Tropical", "Temperate", "Subtropical", "Boreal"]]
    h += [Patch(facecolor=lighten("#555555", a), label=l) for a, l in zip([0.55, 0.32, 0.09, -0.14], AGE_LABELS)]
    ax.legend(handles=h, ncol=2, fontsize=8, frameon=False, loc="center", title="Biome            Age class (yr)", title_fontsize=8)


def map_ax(ax, arr, ext, cmap, vmin, vmax, extend="max"):
    im = ax.imshow(arr, origin="upper", extent=ext, transform=ccrs.PlateCarree(), cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
    ax.add_feature(cfeature.COASTLINE, linewidth=0.25, edgecolor="#555"); ax.add_feature(cfeature.BORDERS, linewidth=0.15, edgecolor="#999")
    ax.set_extent([-180, 180, -58, 80], crs=ccrs.PlateCarree()); ax.axhline(0, color="k", ls="--", lw=0.6); ax.spines["geo"].set_visible(False)
    return im


def fig2(out, fd):
    lat = pd.read_csv(f"{out}/flux_by_latitude_ageclass.csv")
    g = lat.groupby("lat_band").agg(area=("area_Mha", "sum"), flux=("flux_mean_PgC_yr", "sum"), **{c: (c, "sum") for c in S_COLS}).reset_index().sort_values("lat_band")
    rate = g.flux / g.area * 1e3; rsd = np.sqrt(sum(g[c] ** 2 for c in S_COLS)) / g.area * 1e3
    summ = pd.read_csv(f"{out}/summary.csv"); fc = summ[summ.rule == "full_corr"].set_index("quantity")
    za = pd.read_csv(f"{out}/by_zone_ageclass.csv"); zf = za[za.quantity == "flux_2020"].rename(columns={"mean_PgC": "PgC"})
    mean, ext = coarse(f"{out}/rasters/flux_2020_mean.tif", 8)
    fig = plt.figure(figsize=(16, 8))
    axm = fig.add_axes([0.0, 0.06, 0.80, 0.92], projection=ccrs.PlateCarree())
    cmap = LinearSegmentedColormap.from_list("rem", ["#ffffd9", "#e8f5a0", "#a3d96c", "#4cb77a", "#1f8f8b", "#1f5f9f", "#1a2f7a"])
    im = map_ax(axm, np.where(mean > 0, mean, np.nan), ext, cmap, 0, 2)
    cax = fig.add_axes([0.62, 0.10, 0.15, 0.02]); cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="max", ticks=[0, 0.25, 0.5, 1, 1.5, 2])
    cb.set_label("AGC accumulation rate\n(Mg C ha$^{-1}$ yr$^{-1}$)", fontsize=10); cb.ax.tick_params(labelsize=8)
    axd = fig.add_axes([0.01, 0.17, 0.22, 0.40]); donut_ax(axd, zf, f"({fc.loc['flux_2020'].total_PgC:.2f} ± {fc.loc['flux_2020'].sd_PgC:.2f})")
    axl = fig.add_axes([0.01, 0.03, 0.24, 0.13]); legend_ax(axl)
    axp = fig.add_axes([0.83, 0.17, 0.15, 0.74])
    axp.fill_betweenx(g.lat_band, np.clip(rate - rsd, 0, None), rate + rsd, color="#4575b4", alpha=0.25, lw=0)
    axp.plot(rate, g.lat_band, color="#4575b4", lw=1.3, label="Year 2020 (±1 SD)"); axp.set_ylim(-58, 80); axp.axhline(0, color="k", ls="--", lw=0.6)
    axp.set_xlim(0, 3); axp.set_xlabel("Latitudinal AGC accumulation\n(Mg C ha$^{-1}$ yr$^{-1}$)", fontsize=10); axp.set_yticks([]); axp.legend(fontsize=8, frameon=False, loc="lower right")
    for s in ["top", "right", "left"]: axp.spines[s].set_visible(False)
    axp.text(3.05, 0, "0°", va="center", fontsize=8)
    p = f"{fd}/Fig2_composite.png"; fig.savefig(p, dpi=200, bbox_inches="tight", facecolor="white"); plt.close(fig); print("saved", p)


def fig3(out, fd):
    vl = pd.read_csv(f"{out}/variance_decomp_by_latitude_ageclass.csv")
    def prof(metric):
        g = vl[vl.metric == metric].groupby("lat_band").agg(mean=("mean_PgC", "sum"), **{c: (c, "sum") for c in S_COLS}).reset_index().sort_values("lat_band")
        return g.lat_band.values, g["mean"].values, np.sqrt(sum(g[c] ** 2 for c in S_COLS)).values
    summ = pd.read_csv(f"{out}/summary.csv"); fc = summ[summ.rule == "full_corr"].set_index("quantity")
    za = pd.read_csv(f"{out}/by_zone_ageclass.csv")
    cmap = LinearSegmentedColormap.from_list("agb", ["#f2f2f2", "#bdbdbd", "#f6c98a", "#d98c3c", "#8c5a2b", "#5b8c4a", "#1f6b3a", "#0b2f4a"])
    fig = plt.figure(figsize=(14, 12))
    for row, (q, met, lab, extra) in enumerate([("current_stock", "current", "(a)", None), ("unrealized_max", "unrealized", "(b)", "unrealized_2050")]):
        y0 = 0.52 - row * 0.50
        axm = fig.add_axes([0.0, y0, 0.74, 0.47], projection=ccrs.PlateCarree())
        mean, ext = coarse(f"{out}/rasters/{q}_mean.tif", 8)
        im = map_ax(axm, np.where(mean > 0, mean, np.nan), ext, cmap, 0, 220)
        fig.text(0.015, y0 + 0.45, lab, fontsize=14, fontweight="bold")
        axd = fig.add_axes([0.01, y0 + 0.04, 0.20, 0.26])
        zq = za[za.quantity == q].rename(columns={"mean_PgC": "PgC"}); donut_ax(axd, zq, f"({fc.loc[q].total_PgC:.1f} ± {fc.loc[q].sd_PgC:.1f})", fontsize=8)
        axp = fig.add_axes([0.78, y0 + 0.07, 0.17, 0.38])
        for m2, col, l in ([(met, "#4575b4", "Current carbon stock")] if extra is None else [(extra, "#e6b325", "Additional to 2050"), (met, "#b5651d", "Maximum unrealized")]):
            la, mu, sd = prof(m2); axp.fill_betweenx(la, np.clip(mu - sd, 0, None), mu + sd, color=col, alpha=0.25, lw=0); axp.plot(mu, la, color=col, lw=1.3, label=l + " (±1 SD)")
        axp.set_ylim(-58, 80); axp.axhline(0, color="k", ls="--", lw=0.6); axp.set_yticks([]); axp.set_xlim(left=0)
        axp.set_xlabel("Latitudinal AGC\n(Pg C deg$^{-1}$)", fontsize=10); axp.legend(fontsize=8, frameon=False, loc="lower right")
        for s in ["top", "right", "left"]: axp.spines[s].set_visible(False)
    cax = fig.add_axes([0.56, 0.045, 0.16, 0.015]); cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="max", ticks=[0, 50, 100, 150, 200])
    cb.set_label("AGC (Mg C ha$^{-1}$)", fontsize=10); cb.ax.tick_params(labelsize=8)
    axl = fig.add_axes([0.22, 0.03, 0.26, 0.07]); legend_ax(axl)
    p = f"{fd}/Fig3_composite.png"; fig.savefig(p, dpi=200, bbox_inches="tight", facecolor="white"); plt.close(fig); print("saved", p)


def figS11(out, fd, orig):
    a0 = Image.open(orig).convert("RGBA"); a = Image.new("RGB", a0.size, "white"); a.paste(a0, mask=a0.split()[3]); W = a.size[0]
    top = a.crop((0, 0, W, 664))
    b = Image.open(f"{out}/figs/S11b_forest_type_totals_by_biome.png").convert("RGB"); b = b.resize((W, int(b.size[1] * W / b.size[0])), Image.LANCZOS)
    canvas = Image.new("RGB", (W, top.size[1] + b.size[1]), "white"); canvas.paste(top, (0, 0)); canvas.paste(b, (0, top.size[1]))
    from PIL import ImageDraw, ImageFont
    d = ImageDraw.Draw(canvas)
    try: font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 44)
    except Exception: font = ImageFont.load_default()
    d.text((150, top.size[1] + 60), "b)", fill="black", font=font)
    p = f"{fd}/FigS11_composite.png"; canvas.save(p); print("saved", p)


def relmap(path_mean, path_sd, thr):
    mean, ext = coarse(path_mean, 8); sd, _ = coarse(path_sd, 8)
    return np.where(mean > thr, 100 * sd / mean, np.nan), ext


def figS13(out, fd):
    rel, ext = relmap(f"{out}/rasters/flux_2020_mean.tif", f"{out}/rasters/flux_2020_sd.tif", 0.01)
    fig, ax = plt.subplots(figsize=(10, 5.2), subplot_kw={"projection": ccrs.PlateCarree()})
    bc = np.arange(0, 100 + 1e-9, 10); cmap = plt.get_cmap("magma", len(bc))
    im = ax.imshow(rel, origin="upper", extent=ext, transform=ccrs.PlateCarree(), cmap=cmap, norm=BoundaryNorm(bc, cmap.N, extend="max"), interpolation="nearest")
    ax.add_feature(cfeature.COASTLINE, linewidth=0.3); ax.set_global(); ax.set_title("Relative uncertainty of AGC accumulation in 2020 (1 SD / mean)", fontsize=12)
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.04, extend="max", ticks=np.arange(0, 101, 20)); cb.set_label("Relative uncertainty (%)")
    p = f"{fd}/FigS13.png"; fig.savefig(p, dpi=200, bbox_inches="tight", facecolor="white"); plt.close(fig); print("saved", p)


def figS14(out, fd):
    vd = pd.read_csv(f"{out}/variance_decomp_by_zone_ageclass.csv")
    va = vd.S_age_PgC ** 2; vg = vd.S_A_PgC ** 2 + vd.S_k_PgC ** 2 + vd.S_m_PgC ** 2; vd["age"] = 100 * va / (va + vg).replace(0, 1)
    bz = pd.read_csv(f"{out}/by_zone.csv")
    fig, axes = plt.subplots(2, 5, figsize=(19, 10), sharey=True, gridspec_kw={"width_ratios": [1, 1, 1, 1, 1], "hspace": 0.6})
    for ri, (mk, q, lab) in enumerate([("current", "current_stock", "Current"), ("unrealized", "unrealized_max", "Max unrealized")]):
        for ci, age in enumerate(AGE_LABELS + ["all ages"]):
            ax = axes[ri, ci]
            if age == "all ages":
                sub = bz[bz.quantity == q].set_index("zone"); vals = [sub.loc[z, "share_age_pct"] for z in ZONES]
            else:
                sub = vd[(vd.age_class == age) & (vd.metric == mk)].set_index("zone"); vals = [sub.loc[z, "age"] if z in sub.index else 0 for z in ZONES]
            x = np.arange(len(ZONES)); ax.bar(x, vals, color=SRC_COL["age"], width=0.8, edgecolor="white"); ax.bar(x, 100 - np.array(vals), bottom=vals, color=SRC_COL["growth"], width=0.8, edgecolor="white")
            for xi, v in zip(x, vals): ax.text(xi, 50, f"{v:.0f}%", ha="center", va="center", color="white", fontsize=9, fontweight="bold")
            ax.set_title(f"{lab} | {age}" + (" yr" if age != "all ages" else ""), fontsize=12); ax.set_ylim(0, 100); ax.set_xticks(x); ax.set_xticklabels(ZONES, rotation=25, ha="right", fontsize=10)
            ax.grid(True, axis="y", ls="--", alpha=0.3)
            if ci == 0: ax.set_ylabel("Variance share (%)")
    fig.legend(handles=[Patch(facecolor=SRC_COL["age"], label="Forest age"), Patch(facecolor=SRC_COL["growth"], label="Growth curve (A, k, m; sources A–E)")],
               title="Uncertainty source", loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.02), fontsize=11)
    fig.suptitle("Uncertainty decomposition by climate zone and age class", y=1.07, fontsize=14)
    p = f"{fd}/FigS14.png"; fig.savefig(p, dpi=200, bbox_inches="tight", facecolor="white"); plt.close(fig); print("saved", p)


def figS15(out, fd):
    fig, axes = plt.subplots(2, 1, figsize=(10, 10.5), subplot_kw={"projection": ccrs.PlateCarree()})
    bc = np.arange(0, 70 + 1e-9, 10); cmap = plt.get_cmap("magma", len(bc))
    for ax, (q, lab, t) in zip(axes, [("current_stock", "(a) Current AGC stock", 1.0), ("unrealized_max", "(b) Maximum unrealized AGC potential", 1.0)]):
        rel, ext = relmap(f"{out}/rasters/{q}_mean.tif", f"{out}/rasters/{q}_sd.tif", t)
        im = ax.imshow(rel, origin="upper", extent=ext, transform=ccrs.PlateCarree(), cmap=cmap, norm=BoundaryNorm(bc, cmap.N, extend="max"), interpolation="nearest")
        ax.add_feature(cfeature.COASTLINE, linewidth=0.3); ax.set_global(); ax.set_title(f"{lab} — relative uncertainty (1 SD / mean)", fontsize=12)
        cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.03, extend="max", ticks=np.arange(0, 71, 10)); cb.set_label("Relative uncertainty (%)")
    p = f"{fd}/FigS15.png"; fig.savefig(p, dpi=200, bbox_inches="tight", facecolor="white"); plt.close(fig); print("saved", p)


if __name__ == "__main__":
    os.chdir(os.path.expanduser("~/codes"))
    tag = sys.argv[1] if len(sys.argv) > 1 else "A_to_E"
    out = f"tmp_resum_uncertainty/{tag}"; fd = f"{out}/figs_ms"; os.makedirs(fd, exist_ok=True)
    orig_s11 = "secondforest_ms/work/si/word/media/image12.png"
    fig2(out, fd); fig3(out, fd); figS11(out, fd, orig_s11); figS13(out, fd); figS14(out, fd); figS15(out, fd)
