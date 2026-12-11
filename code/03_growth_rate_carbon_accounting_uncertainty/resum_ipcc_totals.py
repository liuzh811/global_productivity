#!/usr/bin/env python
"""
compare_forest_type_totals_ipcc.py
--------------------------------------------------------------------------------
Forest-type GLOBAL ANNUAL AGB-removal TOTALS: this study vs IPCC defaults.
(Addresses Reviewer #1, L161: "Better to give forest-type global annual totals
than growth rates.")

Rather than per-area rates (Fig. S11), this expresses each estimate as an annual
removal TOTAL (Pg C/yr) by forest type, using the SAME forest area for both so the
comparison isolates the rate:

  study_total(type)  = sum of this study's 2020 AGB-carbon removal flux over the type
                       (from growthrate_2020_by_ecoregion_continent_ageclass.csv),
                       with the source-coherent 90% CI used throughout the paper.
  IPCC_total(type)   = sum over age intervals of  IPCC_mean(type, age) * area(type, age),
                       with area taken from this study's per-(type x age) areas.

Forest type = GEZ biome (gez_name), the same layer used elsewhere.  IPCC rates come
from your Fig. S11 source table (gez_name x age_interval x IPCC_mean).

NOTE on definitions (Reviewer #4.3): the IPCC defaults are MEAN annual increments,
whereas this study reports the CURRENT (2020) annual increment; the totals differ
because of both the rate value and this definition, which we state in the caption.

Outputs (tmp_growthrate2020_unc/):
  forest_type_totals_ipcc_vs_ours.csv            (by biome x age, by biome, by zone, global)
  figs/forest_type_totals_by_biome.png           (grouped bars, study vs IPCC, study 90% CI)
  figs/forest_type_totals_by_zone.png
--------------------------------------------------------------------------------
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
# Force inline rendering in the notebook even if an earlier cell in THIS kernel set a
# sticky non-interactive backend (matplotlib.use("Agg") persists for the whole session,
# which is why plt.show() can silently do nothing). Harmless outside a notebook.
try:
    get_ipython().run_line_magic("matplotlib", "inline")
except Exception:
    pass
try:
    plt.switch_backend("module://matplotlib_inline.backend_inline")
except Exception:
    pass

# ============================== CONFIG =========================================
import sys
TAG = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else "A_to_E"
GROWTH_CSV = f"tmp_resum_uncertainty/{TAG}/flux_by_ecoregion_continent_ageclass.csv"
IPCC_CSV   = "s3://forest-productivity-do-not-delete/input-data/growth_rate_summary_stats - withIPCC2.csv"
OUT_DIR    = f"tmp_resum_uncertainty/{TAG}"
OUT_CSV    = os.path.join(OUT_DIR, "forest_type_totals_ipcc_vs_ours.csv")
FIG_BIOME  = os.path.join(OUT_DIR, "figs", "S11b_forest_type_totals_by_biome.png")
FIG_ZONE   = os.path.join(OUT_DIR, "figs", "S11b_forest_type_totals_by_zone.png")

CI_Z   = 1.0   # decision 2026-10-26: report +/- 1 sigma (was 1.645 = 90% CI)
S_COLS = ["S_age_PgC", "S_A_PgC", "S_k_PgC", "S_m_PgC"]

# our 4-class age labels -> IPCC 3-class intervals (raw labels in the IPCC csv)
AGE_TO_IPCC = {"0-20": "0-20 years", "21-50": "20-100 years",
               "51-100": "20-100 years", ">100": ">100 years"}
IPCC_AGE_ORDER = ["0-20 years", "20-100 years", ">100 years"]
# optional IPCC uncertainty columns (used only if present)
IPCC_LO_CANDS = ["IPCC_low", "IPCC_lo", "IPCC_min", "IPCC_lower", "IPCC_p05"]
IPCC_HI_CANDS = ["IPCC_high", "IPCC_hi", "IPCC_max", "IPCC_upper", "IPCC_p95"]

ZONE_OF = {
    "Boreal coniferous forest": "Boreal", "Boreal mountain system": "Boreal",
    "Boreal tundra woodland": "Boreal",
    "Temperate continental forest": "Temperate", "Temperate mountain system": "Temperate",
    "Temperate oceanic forest": "Temperate",
    "Subtropical dry forest": "Subtropical", "Subtropical humid forest": "Subtropical",
    "Subtropical mountain system": "Subtropical",
    "Tropical dry forest": "Tropical", "Tropical moist forest": "Tropical",
    "Tropical mountain system": "Tropical", "Tropical rainforest": "Tropical",
}
ZONES = ["Boreal", "Temperate", "Subtropical", "Tropical"]
GEZ_ABBR = {
    "Boreal coniferous forest": "Bor. con. for.", "Boreal mountain system": "Bor. mt. sys.",
    "Boreal tundra woodland": "Bor. tundra wood.", "Subtropical dry forest": "Subtrop. dry for.",
    "Subtropical humid forest": "Subtrop. hum. for.", "Subtropical mountain system": "Subtrop. mt. sys.",
    "Temperate continental forest": "Temp. cont. for.", "Temperate mountain system": "Temp. mt. sys.",
    "Temperate oceanic forest": "Temp. ocean. for.", "Tropical dry forest": "Trop. dry for.",
    "Tropical moist forest": "Trop. moist for.", "Tropical mountain system": "Trop. mt. sys.",
    "Tropical rainforest": "Trop. rainfor.",
}
BIOME_ORDER = [b for z in ZONES for b in
               [k for k, v in ZONE_OF.items() if v == z]]
# ===============================================================================


def coherent_ci(d):
    return CI_Z * np.sqrt(sum(d[c] ** 2 for c in S_COLS))


def first_present(cols, cands):
    for c in cands:
        if c in cols:
            return c
    return None


def main():
    grow = pd.read_csv(GROWTH_CSV).rename(columns={"ecoregion": "gez_name"})
    grow["ipcc_age"] = grow["age_class"].map(AGE_TO_IPCC)
    grow = grow.dropna(subset=["ipcc_age"])
    print("Sanity check -- study 2020 AGB removal, raw sum of flux over selected "
          "biomes x continents: %.3f Pg C/yr (should match the ~1.58 headline; any "
          "shortfall is biomes/continents not in the selected list)."
          % grow["flux_mean_PgC_yr"].sum())

    # study: aggregate to gez_name x IPCC age interval (sum flux, area, signed sources)
    agg = {"area_Mha": ("area_Mha", "sum"), "flux": ("flux_mean_PgC_yr", "sum")}
    agg.update({c: (c, "sum") for c in S_COLS})
    s = grow.groupby(["gez_name", "ipcc_age"]).agg(**agg).reset_index()
    s["ours_total_PgC_yr"] = s["flux"]
    s["ours_ci90"] = coherent_ci(s)
    s["ours_rate_MgCha_yr"] = np.where(s["area_Mha"] > 0, s["flux"] / s["area_Mha"] * 1e3, np.nan)

    # IPCC table
    ipcc = pd.read_csv(IPCC_CSV)
    ipcc = ipcc.dropna(subset=["gez_name", "age_interval", "IPCC_mean"])
    lo_col = first_present(ipcc.columns, IPCC_LO_CANDS)
    hi_col = first_present(ipcc.columns, IPCC_HI_CANDS)
    keep = ["gez_name", "age_interval", "IPCC_mean"] + [c for c in (lo_col, hi_col) if c]
    ipcc = ipcc[keep].rename(columns={"age_interval": "ipcc_age"})
    # IMPORTANT: the IPCC table has MULTIPLE rows per (gez_name, age_interval)
    # (e.g. one per continent/source). Collapse to ONE row per biome x age by
    # averaging -- otherwise the left-merge below duplicates each study row and
    # inflates ours_total (this is why the global total came out ~3x = 5.0 not 1.58).
    agg_ipcc = {"IPCC_mean": ("IPCC_mean", "mean")}
    if lo_col:
        agg_ipcc[lo_col] = (lo_col, "mean")
    if hi_col:
        agg_ipcc[hi_col] = (hi_col, "mean")
    ipcc = ipcc.groupby(["gez_name", "ipcc_age"], as_index=False).agg(**agg_ipcc)

    df = s.merge(ipcc, on=["gez_name", "ipcc_age"], how="left")
    # IPCC total = rate(MgC/ha/yr) * area(Mha) * 1e-3  -> Pg C/yr  (same area as ours)
    df["ipcc_total_PgC_yr"] = df["IPCC_mean"] * df["area_Mha"] * 1e-3
    if lo_col and hi_col:
        df["ipcc_total_lo"] = df[lo_col] * df["area_Mha"] * 1e-3
        df["ipcc_total_hi"] = df[hi_col] * df["area_Mha"] * 1e-3
    df["zone"] = df["gez_name"].map(ZONE_OF)
    df["gez_abbrev"] = df["gez_name"].map(GEZ_ABBR)

    # ---- roll-ups ----
    def rollup(level_cols):
        a = {"area_Mha": ("area_Mha", "sum"), "ours_total_PgC_yr": ("ours_total_PgC_yr", "sum"),
             "ipcc_total_PgC_yr": ("ipcc_total_PgC_yr", "sum")}
        a.update({c: (c, "sum") for c in S_COLS})
        g = df.groupby(level_cols).agg(**a).reset_index()
        g["ours_ci90"] = coherent_ci(g)
        return g

    by_biome = rollup(["zone", "gez_name", "gez_abbrev"])
    by_zone  = rollup(["zone"])
    glob = pd.DataFrame([{
        "level": "GLOBAL",
        "ours_total_PgC_yr": df["ours_total_PgC_yr"].sum(),
        "ours_ci90": CI_Z * np.sqrt(sum(df[c].sum() ** 2 for c in S_COLS)),
        "ipcc_total_PgC_yr": df["ipcc_total_PgC_yr"].sum(),
    }])

    # ---- write a tidy CSV with all levels ----
    detail = df[["zone", "gez_name", "gez_abbrev", "ipcc_age", "area_Mha",
                 "ours_rate_MgCha_yr", "IPCC_mean",
                 "ours_total_PgC_yr", "ours_ci90", "ipcc_total_PgC_yr"]].copy()
    detail.insert(0, "level", "biome_x_age")
    bb = by_biome.assign(level="biome")[["level", "zone", "gez_name", "gez_abbrev",
                                         "area_Mha", "ours_total_PgC_yr", "ours_ci90",
                                         "ipcc_total_PgC_yr"]]
    bz = by_zone.assign(level="zone")[["level", "zone", "area_Mha", "ours_total_PgC_yr",
                                       "ours_ci90", "ipcc_total_PgC_yr"]]
    os.makedirs(OUT_DIR, exist_ok=True)
    out = pd.concat([detail, bb, bz, glob], ignore_index=True)
    for c in out.select_dtypes(include="number").columns:
        out[c] = out[c].round(4)
    out.to_csv(OUT_CSV, index=False)
    pd.set_option("display.width", 200, "display.max_columns", 30)
    print("By biome (Pg C/yr):")
    print(by_biome[["gez_abbrev", "ours_total_PgC_yr", "ours_ci90", "ipcc_total_PgC_yr"]].to_string(index=False))
    g = glob.iloc[0]
    print("\nGLOBAL forest removal total:  ours = %.3f +/- %.3f Pg C/yr ;  IPCC-implied = %.3f Pg C/yr ;  ratio ours/IPCC = %.2f"
          % (g.ours_total_PgC_yr, g.ours_ci90, g.ipcc_total_PgC_yr,
             g.ours_total_PgC_yr / g.ipcc_total_PgC_yr if g.ipcc_total_PgC_yr else np.nan))
    print("Written:", OUT_CSV)

    # ---- figures ----
    # FONT_BASE = 16
    def grouped_bar(frame, labelcol, order, path, title):
        frame = frame.set_index(labelcol).reindex([o for o in order if o in set(frame[labelcol])]).reset_index() \
            if order else frame
        x = np.arange(len(frame)); w = 0.4
        # fig, ax = plt.subplots(figsize=(max(7, 0.7 * len(frame) + 3), 5))
        fig, ax = plt.subplots(figsize=(10, 5))

        ax.bar(x - w / 2, frame.ours_total_PgC_yr, w, yerr=frame.ours_ci90, capsize=3,
               label="This study", color="#2c7a3f")
        ax.bar(x + w / 2, frame.ipcc_total_PgC_yr, w, label="IPCC default", color="#9e9ac8")
        ax.set_xticks(x); ax.set_xticklabels(frame[labelcol], rotation=45, ha="right")
        ax.set_ylabel("Annual AGB carbon removal (Pg C yr$^{-1}$)")
        ax.set_title(title); ax.legend(loc='upper right', frameon=False)
        fig.tight_layout(); os.makedirs(os.path.dirname(path), exist_ok=True)
        fig.savefig(path, dpi=200, bbox_inches="tight"); print("Written:", path)
        plt.show()

    grouped_bar(by_biome.copy(), "gez_abbrev",
                [GEZ_ABBR[b] for b in BIOME_ORDER], FIG_BIOME,
                "Annual AGB carbon removal total: this study vs IPCC")
    grouped_bar(by_zone.copy(), "zone", ZONES, FIG_ZONE,
                "Climate-zone annual AGB carbon removal total: this study vs IPCC")


if __name__ == "__main__":
    main()