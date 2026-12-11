#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
resum_numbers_sheet.py -- fill-in sheet: every manuscript / response number that the
uncertainty decisions of 2026-10-26 change, old value -> new value.

Conventions: full_corr (source-coherent) rule, +/- 1 sigma in text (90 % CI = 1.645 sigma
given alongside), totals from the A_to_E run (sources A-E), means unchanged by inflation.
Usage: python resum_numbers_sheet.py A_to_E [E_only]   -> prints and writes <tag>/numbers_sheet.md
"""
import os, sys
import numpy as np
import pandas as pd

S_COLS = ["S_age_PgC", "S_A_PgC", "S_k_PgC", "S_m_PgC"]
CI_Z = 1.645


def coh(df):
    s = df[S_COLS].sum()
    return float(np.sqrt((s ** 2).sum()))


def load(tag):
    d = os.path.join("tmp_resum_uncertainty", tag)
    t = dict(summ=pd.read_csv(f"{d}/summary.csv"), age=pd.read_csv(f"{d}/by_age_class.csv"),
             za=pd.read_csv(f"{d}/by_zone_ageclass.csv"), zone=pd.read_csv(f"{d}/by_zone.csv"),
             loc=pd.read_csv(f"{d}/age_localization.csv"))
    p = f"{d}/forest_type_totals_ipcc_vs_ours.csv"
    t["ipcc"] = pd.read_csv(p) if os.path.exists(p) else None
    return t


def fmt(m, sd, nd=2):
    return f"{m:.{nd}f} ± {sd:.{nd}f}"


def main(tag, ref_tag=None):
    T = load(tag); R = load(ref_tag) if ref_tag else None
    fc = T["summ"][T["summ"].rule == "full_corr"].set_index("quantity")
    qd = T["summ"][T["summ"].rule == "quadrature"].set_index("quantity")
    age = T["age"]; za = T["za"]; zone = T["zone"].set_index(["quantity", "zone"]); loc = T["loc"]
    L = []
    def row(where, old, new, note=""):
        L.append((where, old, new, note))

    # ---------------- headline totals ----------------
    for q, lab, old in (("flux_2020", "2020 gross AGC accumulation (PgC/yr)", "1.58 ± 0.77 (90% CI)"),
                        ("current_stock", "current AGC stock (PgC)", "303.4 ± 34.9 (1σ, labelled 90% CI)"),
                        ("unrealized_max", "max unrealized AGC (PgC)", "123.8 ± 33.5 (1σ, labelled 90% CI)"),
                        ("stock_max", "max potential stock (PgC)", "≈427"),
                        ("unrealized_2050", "unrealized by 2050 (PgC)", "47.1 ± 12.3"),
                        ("unrealized_2100", "unrealized by 2100 (PgC)", "≈83")):
        r = fc.loc[q]
        row(lab, old, f"{fmt(r.total_PgC, r.sd_PgC, 1 if q != 'flux_2020' else 2)} (1σ; 90% CI ±{r.ci90_half:.{1 if q != 'flux_2020' else 2}f})")
    # ---------------- variance shares ----------------
    for q, lab, old in (("flux_2020", "age share of variance, 2020 accumulation", "97.2%"),
                        ("current_stock", "age share, current stock", "92.9%"),
                        ("unrealized_max", "age share, unrealized potential", "96.1%")):
        r = fc.loc[q]
        row(lab, old, f"{r.share_age_pct:.1f}% (growth curve {r.share_params_pct:.1f}%: A {r.share_A_pct:.1f}, k {r.share_k_pct:.1f}, m {r.share_m_pct:.1f})")
    row("Methods 4.1: 'dominated by forest age (≈97%), A (≈3%), k and m (≈1%)'", "97 / 3 / 1",
        f"age {fc.loc['flux_2020'].share_age_pct:.0f}% / A {fc.loc['flux_2020'].share_A_pct:.0f}% / k+m {fc.loc['flux_2020'].share_k_pct + fc.loc['flux_2020'].share_m_pct:.0f}%")
    row("independent-pixel bound age shares (current, unrealized, flux)", "98.2 / 98.9 / 99.3%",
        f"{qd.loc['current_stock'].share_age_pct:.1f} / {qd.loc['unrealized_max'].share_age_pct:.1f} / {qd.loc['flux_2020'].share_age_pct:.1f}%")
    if R is not None:
        rf = R["summ"][R["summ"].rule == "full_corr"].set_index("quantity")
        row("source-E-only shares (for the reply: what the old 3% was)", "—",
            "age share flux/current/unrealized = " + " / ".join(f"{rf.loc[q].share_age_pct:.0f}%" for q in ("flux_2020", "current_stock", "unrealized_max"))
            + f"; E-only 1σ: flux {rf.loc['flux_2020'].sd_PgC:.2f}, stock {rf.loc['current_stock'].sd_PgC:.1f}, unrealized {rf.loc['unrealized_max'].sd_PgC:.1f}")
    # ---------------- age localization ----------------
    for q, lab, old in (("flux_2020", "age-related accumulation uncertainty from stands <30 / <100 / >100 yr", "65 / 93 / 7%"),
                        ("current_stock", "age contribution to current stock from stands <30 / <100 / >100 yr", "59 / 90 / 10%")):
        r = loc[(loc.quantity == q) & (loc.rule == "abs")].iloc[0]
        row(lab, old, f"{r.share_below_30_pct:.0f} / {r.share_below_100_pct:.0f} / {r.share_above_100_pct:.0f}% (|c| rule)")
    # ---------------- flux by age class ----------------
    fa = age[age.quantity == "flux_2020"].set_index("age_class")
    tot = fc.loc["flux_2020"].total_PgC
    for ac, old in (("0-20", "0.52 ± 0.25"), ("21-50", "0.38 ± 0.26"), ("51-100", "—"), (">100", "—")):
        r = fa.loc[ac]
        row(f"2020 accumulation, {ac} yr (PgC/yr)", old, f"{fmt(r.total_PgC, r.sd_fullcorr)} ({r.share_of_total_pct:.0f}% of total; area {r.area_Mha:.0f} Mha)")
    sub = fa.loc[["0-20", "21-50", "51-100"]]
    row("2020 accumulation, forests <100 yr", "1.27 ± 0.66 (80%)", f"{fmt(sub.total_PgC.sum(), coh(sub))} ({100 * sub.total_PgC.sum() / tot:.0f}% of total)")
    sub = fa.loc[["0-20", "21-50"]]
    row("young to middle-aged (<50 yr) accumulation (abstract '~0.91')", "~0.91", f"{sub.total_PgC.sum():.2f} ± {coh(sub):.2f}")
    zf = za[za.quantity == "flux_2020"].set_index(["zone", "age_class"])
    if ("Tropical", "0-20") in zf.index:
        r = zf.loc[("Tropical", "0-20")]
        row("young tropical forests accumulation", "0.42 ± 0.15 (480 Mha)", f"{fmt(r.mean_PgC, r.sd_PgC)} ({r.area_Mha:.0f} Mha)")
    for z, old in (("Tropical", "0.67 ± 0.60"), ("Temperate", "0.30 ± 0.09"), ("Boreal", "—"), ("Subtropical", "—")):
        if ("flux_2020", z) in zone.index:
            r = zone.loc[("flux_2020", z)]
            row(f"2020 accumulation, {z} (PgC/yr)", old, fmt(r.mean_PgC, r.sd_PgC))
    # ---------------- stocks by class ----------------
    ca = age[age.quantity == "current_stock"].set_index("age_class")
    r = ca.loc[">100"]
    row("current stock in forests >100 yr", "~227.9 ± 19 (75%)", f"{fmt(r.total_PgC, r.sd_fullcorr, 1)} ({r.share_of_total_pct:.0f}%)")
    ua = age[age.quantity == "unrealized_max"].set_index("age_class")
    for ac, old in (("0-20", "44.4 ± 15.0 (36%)"), ("21-50", "28.6 (23.1%)")):
        r = ua.loc[ac]
        row(f"max unrealized, {ac} yr", old, f"{fmt(r.total_PgC, r.sd_fullcorr, 1)} ({r.share_of_total_pct:.0f}%)")
    sub = ua.loc[["0-20", "21-50", "51-100"]]
    row("max unrealized held by forests <100 yr", "~80%", f"{100 * sub.total_PgC.sum() / fc.loc['unrealized_max'].total_PgC:.0f}%")
    z5 = za[za.quantity == "unrealized_2050"].set_index(["zone", "age_class"])
    if ("Tropical", "0-20") in z5.index:
        r = z5.loc[("Tropical", "0-20")]
        row("tropical young forests potential by 2050 (abstract)", "14.2 ± 5.5", fmt(r.mean_PgC, r.sd_PgC, 1))
    # ---------------- IPCC ----------------
    if T["ipcc"] is not None:
        g = T["ipcc"]
        gg = g[g.level.astype(str).str.lower().eq("global")] if "level" in g.columns else g.tail(1)
        if len(gg):
            o, c, i = float(gg.ours_total_PgC_yr.iloc[0]), float(gg.ours_ci90.iloc[0]), float(gg.ipcc_total_PgC_yr.iloc[0])
            row("IPCC-implied total vs ours (assessed biomes)", "2.15 vs 1.58 ± 0.77 (36% above)",
                f"{i:.2f} vs {o:.2f} ± {c:.2f} (1σ) ({100 * (i / o - 1):+.0f}%); 90% CI ±{CI_Z * c:.2f} -> IPCC {'inside' if abs(i - o) <= CI_Z * c else 'outside'}")
    # ---------------- forest area ----------------
    row("forest area total / 0-20 / 21-50 (Mha)", "4160 / 628 / 476",
        f"{fa.area_Mha.sum():.0f} / {fa.loc['0-20'].area_Mha:.0f} / {fa.loc['21-50'].area_Mha:.0f}")

    df = pd.DataFrame(L, columns=["item", "old (manuscript 2026-09-17)", "new", "note"])
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
    print(df.drop(columns="note").to_string(index=False))
    out = os.path.join("tmp_resum_uncertainty", tag, "numbers_sheet.md")
    with open(out, "w") as fh:
        fh.write(f"# Fill-in sheet ({tag}; full_corr rule; ±1σ, 90% CI = 1.645σ)\n\n| item | old | new |\n|---|---|---|\n")
        for it, o, n, _ in L:
            fh.write(f"| {it} | {o} | {n} |\n")
    print("written", out)


if __name__ == "__main__":
    os.chdir(os.path.expanduser("~/codes"))
    main(sys.argv[1] if len(sys.argv) > 1 else "A_to_E", sys.argv[2] if len(sys.argv) > 2 else None)
