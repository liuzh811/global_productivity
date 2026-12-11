#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
summarise_D_block.py -- tables for the SI section on the spatial-block test of source D.

Inputs : round2/out/D_block/{baseline,D_random,D_block1,D_nofield}_all.csv (cr_fit_py.py)
         results_uncertainty_A_D/... published per-stratum source variances (Table S4 pipeline)
Outputs: round2/out/D_block/
  D_block_summary_by_metric.csv      pooled statistics per scenario x growth metric (two cell sets)
  D_block_summary_by_zone.csv        same by climate zone
  D_block_share_vs_published.csv     published D share vs the share the block / no-field variants
                                     would take, per age metric (pixel-weighted over biome x continent)
  D_block_cells.csv                  per-cell changes (for the map figure)
"""
import os, numpy as np, pandas as pd

ROOT = "/home/ubuntu/codes/secondforest_ms/round2"; OUT = os.path.join(ROOT, "out", "D_block")
RD = "/home/ubuntu/codes/results_uncertainty_A_D"
TAB = os.path.join(RD, "uncertainty_A_E_by_biome_continent_age", "tables")
VALID = dict(R2=0.5, k_min=0.0, k_max=0.5, m_min=0.0, m_max=10.0)
METRICS = ["G_0_20", "G_20_100", "G_100_300"]
AGECLASS = {"G_0_20": "0-20", "G_20_100": "20-100", "G_100_300": "100-300"}
ZONE_OF = lambda b: next((z for z in ("Boreal", "Temperate", "Subtropical", "Tropical") if str(b).startswith(z)), "Other")


def valid(df, bad):
    return df[(df.status == "success") & (df.R_square > VALID["R2"]) & (df.fit_A > 0) & (df.fit_k > VALID["k_min"]) &
              (df.fit_k < VALID["k_max"]) & (df.fit_m > VALID["m_min"]) & (df.fit_m < VALID["m_max"]) & ~df.id.isin(bad)]


def main():
    bad = pd.read_csv(os.path.join(ROOT, "data", "bad_ids.csv")).id.astype(int).tolist()
    base = valid(pd.read_csv(os.path.join(OUT, "baseline_all.csv")), bad).set_index("id")
    strata = pd.read_csv(os.path.join(TAB, "grid_1d_biome_continent_assignment.csv")).set_index("id")
    base = base.join(strata, how="left")
    base["zone"] = base.biome_name.map(ZONE_OF)
    rows = []; cells = []
    for scen in ("D_random", "D_block1", "D_nofield"):
        d = valid(pd.read_csv(os.path.join(OUT, f"{scen}_all.csv")), bad)
        d = d[d.id.isin(base.index)].copy()
        for mt in METRICS + ["fit_k", "fit_m"]:
            b = base.loc[d.id, mt].values
            d["d_" + mt] = np.where(np.abs(b) > 1e-12, 100 * (d[mt].values - b) / b, np.nan)
        d["zone"] = base.loc[d.id, "zone"].values
        d["biome_name"] = base.loc[d.id, "biome_name"].values; d["continent_name"] = base.loc[d.id, "continent_name"].values
        d["scen"] = scen
        cells.append(d)
        # cell set 1: cells with plots (where the test acts); set 2: all valid cells, zeros where no plots (paper convention)
        n_noplot = int((base.n_field == 0).sum())
        for mt in METRICS:
            x = d["d_" + mt].values; x = x[np.isfinite(x)]
            for cellset, xx in (("cells with field plots", x),
                                ("all valid cells (zeros where no plots)", np.concatenate([x, np.zeros(n_noplot * (len(x) // max(d.id.nunique(), 1)))]))):
                rows.append(dict(scenario=scen, metric=mt, cell_set=cellset, n_cells=d.id.nunique() + (n_noplot if cellset.startswith("all") else 0),
                                 n_refits=len(xx), median_abs_change_pct=np.median(np.abs(xx)), mean_change_pct=np.mean(xx),
                                 sd_change_pct=np.std(xx, ddof=1), var_change_pct2=np.var(xx, ddof=1),
                                 p025=np.percentile(xx, 2.5), p975=np.percentile(xx, 97.5),
                                 share_abs_change_gt10pct=100 * np.mean(np.abs(xx) > 10)))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "D_block_summary_by_metric.csv"), index=False)
    allc = pd.concat(cells); allc.to_csv(os.path.join(OUT, "D_block_cells.csv"), index=False)
    # by zone, cells with plots
    rz = []
    for (scen, zone), g in allc.groupby(["scen", "zone"]):
        for mt in METRICS:
            x = g["d_" + mt].values; x = x[np.isfinite(x)]
            if x.size < 5: continue
            rz.append(dict(scenario=scen, zone=zone, metric=mt, n_cells=g.id.nunique(), n_refits=x.size, median_abs_change_pct=np.median(np.abs(x)),
                           mean_change_pct=x.mean(), sd_change_pct=x.std(ddof=1), p025=np.percentile(x, 2.5), p975=np.percentile(x, 97.5)))
    pd.DataFrame(rz).to_csv(os.path.join(OUT, "D_block_summary_by_zone.csv"), index=False)
    # share vs published: per biome x continent stratum, pooled variance incl. zeros for no-plot cells
    sv = pd.read_csv(os.path.join(TAB, "source_variance_AE_by_biome_continent_age.csv"))
    sv = sv[sv.metric.isin(METRICS)]
    E = pd.read_csv(os.path.join(TAB, "E_RF_downscaling_uncertainty_by_biome_continent_age.csv"))[["biome_name", "continent_name", "n_valid_pixels"]].drop_duplicates()
    tot = sv.groupby(["biome_name", "continent_name", "metric"]).var_rel_change_pct2.sum().rename("V_total")
    vD = sv[sv.source.str.startswith("D")].set_index(["biome_name", "continent_name", "metric"]).var_rel_change_pct2.rename("v_D_published")
    out = []
    for scen in ("D_random", "D_block1", "D_nofield"):
        d = allc[allc.scen == scen]
        for (bn, cn), g in d.groupby(["biome_name", "continent_name"]):
            # cells in this stratum without plots contribute zero change (paper convention); replicate per refit count
            ids_strat = base[(base.biome_name == bn) & (base.continent_name == cn)].index
            n_zero = int((base.loc[ids_strat, "n_field"] == 0).sum())
            per_cell = max(1, int(round(len(g) / max(g.id.nunique(), 1))))
            for mt in METRICS:
                x = g["d_" + mt].values; x = x[np.isfinite(x)]
                xx = np.concatenate([x, np.zeros(n_zero * per_cell)])
                if xx.size < 3: continue
                out.append(dict(scenario=scen, biome_name=bn, continent_name=cn, metric=mt, v_new=np.var(xx, ddof=1), n_cells_plots=g.id.nunique(), n_cells_noplots=n_zero))
    o = pd.DataFrame(out).set_index(["biome_name", "continent_name", "metric"]).join(tot).join(vD).reset_index()
    o = o.merge(E, on=["biome_name", "continent_name"], how="left")
    o["share_D_published_pct"] = 100 * o.v_D_published / o.V_total
    o["share_new_pct"] = 100 * o.v_new / (o.V_total - o.v_D_published.fillna(0) + o.v_new)
    o.to_csv(os.path.join(OUT, "D_block_share_by_stratum.csv"), index=False)
    w = o.dropna(subset=["n_valid_pixels", "V_total"])
    g = w.groupby(["scenario", "metric"]).apply(lambda t: pd.Series(dict(
        share_D_published_pct=np.average(t.share_D_published_pct.fillna(0), weights=t.n_valid_pixels),
        share_new_pct=np.average(t.share_new_pct, weights=t.n_valid_pixels),
        v_D_published=np.average(t.v_D_published.fillna(0), weights=t.n_valid_pixels),
        v_new=np.average(t.v_new, weights=t.n_valid_pixels),
        n_strata=len(t)))).reset_index()
    g["age_class"] = g.metric.map(AGECLASS)
    g.to_csv(os.path.join(OUT, "D_block_share_vs_published.csv"), index=False)
    print(pd.DataFrame(rows).round(2).to_string()); print(g.round(2).to_string())


if __name__ == "__main__":
    main()
