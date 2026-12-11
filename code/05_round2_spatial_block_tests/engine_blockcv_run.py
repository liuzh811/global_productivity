#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""engine_blockcv_run.py -- sensitivity propagation with the spatial-block error floor.
Reads the 10-degree-block relative RMSE of A, k, m from numbers.json, runs resum_engine_blockcv.py
(tag 'blockcv', same age-class inflation table as the A_to_E run) from ~/codes, and writes the
source-coherent 1-sigma of flux_2020, current_stock and unrealized_max back into numbers.json."""
import os, sys, json, subprocess, csv

R2 = os.path.expanduser("~/codes/secondforest_ms/round2"); CODES = os.path.expanduser("~/codes")
NJ = os.path.join(R2, "out", "rf_block_cv", "numbers.json"); NUM = json.load(open(NJ))
rel = {p: NUM[f"b10_medae_pct_{p}"] / 100.0 for p in "Akm"}   # median absolute relative error of the 10-degree-block CV
print("block-CV relative RMSE floors:", rel, flush=True)
env = dict(os.environ, RESUM_BLOCK_REL=json.dumps(rel))
if "--skip-run" not in sys.argv:
    subprocess.run([sys.executable, os.path.join(R2, "scripts", "resum_engine_blockcv.py"), "blockcv",
                    "tmp_resum_uncertainty/inflation_by_ageclass.csv"], cwd=CODES, env=env, check=True)
rows = list(csv.DictReader(open(os.path.join(CODES, "tmp_resum_uncertainty", "blockcv", "summary.csv"))))
pick = {r["quantity"]: float(r["sd_PgC"]) for r in rows if r["rule"] == "full_corr"}
NUM["flux_sd_block"] = pick["flux_2020"]; NUM["stock_sd_block"] = pick["current_stock"]; NUM["unreal_sd_block"] = pick["unrealized_max"]
shares = {r["quantity"]: (float(r["share_params_pct"]), float(r["share_age_pct"])) for r in rows if r["rule"] == "full_corr"}
NUM["blockcv_shares"] = shares
json.dump(NUM, open(NJ, "w"), indent=1)
print("engine sensitivity:", {k: NUM[k] for k in ("flux_sd_block", "stock_sd_block", "unreal_sd_block")}, shares)
