#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""rf_postprocess.py -- numbers.json (RF part) + Figure S23 from the rf_block_cv.py outputs.
Engine numbers (flux_sd_block etc.) are added later by engine_blockcv.py; placeholders here."""
import os, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import geopandas as gpd

ROOT = "/home/ubuntu/codes/secondforest_ms/round2"; OUT = os.path.join(ROOT, "out", "rf_block_cv"); FIG = os.path.join(ROOT, "out", "figs")
os.makedirs(FIG, exist_ok=True)
m = pd.read_csv(os.path.join(OUT, "cv_metrics_all.csv")); ens = m[m.kind.str.startswith("ensemble")]
st = pd.read_csv(os.path.join(OUT, "cv_metrics_stratified.csv")); sig = json.load(open(os.path.join(OUT, "sigma_E_relative.json")))
oof = pd.read_csv(os.path.join(OUT, "oof_predictions.csv"))
KEY = {"random": "rnd", "block10": "b10", "block20": "b20", "continent": "cont", "biome_cont": "bc"}
PAR = {"fit_A": "A", "fit_k": "k", "fit_m": "m"}
NUM = dict(n_rows=int(len(oof)))
for _, r in ens.iterrows():
    NUM[f"{KEY[r.scheme]}_r2_{PAR[r.target]}"] = float(r.r2); NUM[f"{KEY[r.scheme]}_rmse_pct_{PAR[r.target]}"] = float(r.rel_rmse_pct)
    NUM[f"{KEY[r.scheme]}_bias_pct_{PAR[r.target]}"] = float(r.rel_bias_pct)
nf = {"random": 5, "block10": 5, "block20": 5, "continent": int(oof.continent.nunique()), "biome_cont": int((oof.biome_cont.value_counts() >= 20).sum())}
for s, k in KEY.items(): NUM[f"{k}_nfold"] = nf[s]
for p in PAR: NUM[f"sigE_pct_{PAR[p]}"] = sig[p]["median_rel_sigma_E_pct"]; NUM[f"sigE_rms_pct_{PAR[p]}"] = sig[p]["rms_rel_sigma_E_pct"]
# no-plot vs plot cells under block10
fp = st[(st.scheme == "block10") & (st.stratum_type == "field_present")]
w = {}
for p in PAR:
    a = fp[(fp.target == p) & (fp.stratum.str.startswith("plots"))].rel_rmse_pct.values; b = fp[(fp.target == p) & (fp.stratum.str.startswith("no plots"))].rel_rmse_pct.values
    w[PAR[p]] = (float(a[0]) if len(a) else np.nan, float(b[0]) if len(b) else np.nan)
NUM.update({f"b10_rmse_pct_plots_{k}": v[0] for k, v in w.items()}); NUM.update({f"b10_rmse_pct_noplots_{k}": v[1] for k, v in w.items()})
NUM["noplot_vs_plot"] = ("with block-wise errors of %.0f%%, %.0f%% and %.0f%% of the mean for Amax, k and m, against %.0f%%, %.0f%% and %.0f%% in cells that have plots"
                         % (w["A"][1], w["k"][1], w["m"][1], w["A"][0], w["k"][0], w["m"][0]))
# robust per-cell relative errors (median absolute, 75th percentile) -- the RMSE/mean figures are dominated by the long tails of k and m
def medae(col, tgt):
    r = 100 * np.abs(oof[col] - oof[tgt]) / np.abs(oof[tgt]); r = r[np.isfinite(r)]
    return float(np.median(r)), float(np.percentile(r, 75))
MEDAE = {}
for s, k in KEY.items():
    for p in PAR:
        md, p75 = medae(f"oof_{p}_{s}", p); NUM[f"{k}_medae_pct_{PAR[p]}"] = md; NUM[f"{k}_p75ae_pct_{PAR[p]}"] = p75; MEDAE[(s, p)] = md
for p in PAR:
    for lab, key in (("plots", oof.n_field_3x3 > 0), ("noplots", oof.n_field_3x3 == 0)):
        r = 100 * np.abs(oof.loc[key, f"oof_{p}_block10"] - oof.loc[key, p]) / np.abs(oof.loc[key, p]); NUM[f"b10_medae_pct_{lab}_{PAR[p]}"] = float(np.nanmedian(r))
NUM["noplot_vs_plot"] = ("with median block-wise errors of %.0f%%, %.0f%% and %.0f%% of the fitted value for Amax, k and m, against %.0f%%, %.0f%% and %.0f%% in cells that have plots"
                         % tuple(NUM[f"b10_medae_pct_{l}_{p}"] for l in ("noplots", "plots") for p in "Akm"))
for k in ("flux_sd_block", "stock_sd_block", "unreal_sd_block"): NUM.setdefault(k, float("nan"))
prev = os.path.join(OUT, "numbers.json")
if os.path.exists(prev):
    old = json.load(open(prev)); [NUM.__setitem__(k, old[k]) for k in ("flux_sd_block", "stock_sd_block", "unreal_sd_block") if k in old and np.isfinite(old[k])]
json.dump(NUM, open(prev, "w"), indent=1); print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in NUM.items()}, indent=0)[:3000])

# ------------------------------------------------------------------ Figure S23
C = {"A": "#2a78d6", "k": "#eb6834", "m": "#1baf7a"}
SCH = [("random", "random"), ("block10", "10° blocks"), ("block20", "20° blocks"), ("continent", "continent out"), ("biome_cont", "zone × continent out")]
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8a8984", "xtick.color": "#52514e", "ytick.color": "#52514e", "axes.titleweight": "bold"})
fig = plt.figure(figsize=(7.2, 6.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15], hspace=0.5, wspace=0.3)
x = np.arange(len(SCH)); wd = 0.26
ax = fig.add_subplot(gs[0, 0])
for i, p in enumerate(PAR):
    vals = [float(ens[(ens.scheme == s) & (ens.target == p)].r2.iloc[0]) for s, _ in SCH]
    ax.bar(x + (i - 1) * wd, vals, wd, color=C[PAR[p]], label=PAR[p] if PAR[p] != "A" else "Amax")
ax.set_xticks(x); ax.set_xticklabels([l for _, l in SCH], rotation=25, ha="right"); ax.set_ylabel("out-of-sample R²"); ax.set_ylim(0, 1)
ax.set_title("(a) skill by cross-validation scheme", loc="left", fontsize=8); ax.legend(frameon=False, fontsize=7, ncol=3); ax.grid(axis="y", color="#e6e5e0", lw=0.6); ax.set_axisbelow(True)
ax = fig.add_subplot(gs[0, 1])
for i, p in enumerate(PAR):
    vals = [MEDAE[(s, p)] for s, _ in SCH]
    ax.bar(x + (i - 1) * wd, vals, wd, color=C[PAR[p]])
    ax.axhline(sig[p]["median_rel_sigma_E_pct"], color=C[PAR[p]], lw=1, ls="--")
ax.text(-0.45, ax.get_ylim()[1] * 0.97 if False else 78, "dashed: source-E σ (median per pixel)", ha="left", va="top", fontsize=7, color="#52514e")
ax.set_xticks(x); ax.set_xticklabels([l for _, l in SCH], rotation=25, ha="right"); ax.set_ylabel("median |error| (% of fitted value)")
ax.set_title("(b) error by scheme vs source-E σ", loc="left", fontsize=8); ax.grid(axis="y", color="#e6e5e0", lw=0.6); ax.set_axisbelow(True)
# (c) distance to nearest plot
ax = fig.add_subplot(gs[1, 0])
order = ["<0.5", "0.5-1.5", "1.5-3", "3-6", ">6"]; xx = np.arange(len(order))
for i, p in enumerate(PAR):
    r = 100 * np.abs(oof[f"oof_{p}_block10"] - oof[p]) / np.abs(oof[p])
    vals = [float(np.nanmedian(r[oof.dist_bin.astype(str) == o])) for o in order]
    ax.bar(xx + (i - 1) * wd, vals, wd, color=C[PAR[p]])
ax.set_xticks(xx); ax.set_xticklabels(order); ax.set_xlabel("distance to nearest field plot (degrees)"); ax.set_ylabel("10°-block median |error| (%)")
ax.set_title("(c) block error vs distance to plots", loc="left", fontsize=8); ax.grid(axis="y", color="#e6e5e0", lw=0.6); ax.set_axisbelow(True)
# (d) residual map Amax block10
ax = fig.add_subplot(gs[1, 1])
world = gpd.read_file(os.path.join(ROOT, "data", "continent", "continent_simplified.shp"))
world.plot(ax=ax, color="#f0efec", edgecolor="#d6d5cf", lw=0.3)
res = 100 * (oof["oof_fit_A_block10"] - oof["fit_A"]) / oof["fit_A"]
sc = ax.scatter(oof.Longitude, oof.Latitude, c=res.clip(-50, 50), cmap="RdBu_r", vmin=-50, vmax=50, s=1.2, linewidths=0)
ax.set_xlim(-170, 180); ax.set_ylim(-50, 75); ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal")
for s in ax.spines.values(): s.set_visible(False)
ax.set_title("(d) 10°-block residual of Amax", loc="left", fontsize=8)
cb = fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.05, pad=0.02, aspect=35); cb.set_label("predicted − fitted (%)", fontsize=7); cb.ax.tick_params(labelsize=7)
fig.savefig(os.path.join(FIG, "FigS_rf_block_cv.png"), dpi=300, bbox_inches="tight"); fig.savefig(os.path.join(FIG, "FigS_rf_block_cv.pdf"), bbox_inches="tight")
print("figure saved")
