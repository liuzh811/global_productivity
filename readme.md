# Repository overview

Code for the manuscript

Liu et al., *Recovering young forests dominate the current and future land carbon sink* (Nature Geoscience, in revision).

The repository holds the processing and analysis code, organised by the Methods section each part implements, the
figure scripts and the field-plot data. Large inputs (the 100-m AGB map, disturbance-year and forest-age maps, the predictor rasters) are not
stored here; their sources are listed in Supplementary Table S1 and in the Data availability statement, and the paths at
the top of each script point to where they are expected.

## code/

| Folder | Methods section | What it does | Language / inputs |
| --- | --- | --- | --- |
| `01_curve_fitting/` | 1.1, 1.2 | `cr_growth_curve_fitting_1deg.R` fits the Chapman–Richards curve AGB(t) = A·(1 − e<sup>−kt</sup>)<sup>m</sup> in every 1° cell from the remote-sensing age–biomass pairs, the field plots and the old-forest sample: A is the 95th percentile of old-forest biomass around the cell, k and m are fitted to the 3-year age-bin medians. It writes the 1° parameter table (all cells and the cells that pass the validity filter), the age-bin medians and the fitted curves. | R (dplyr, data.table, minpack.lm, sf). Inputs: `rs_data_35_with_location.csv`, `old_forest_all_new_with_location.csv`, `combined_field_data.csv` (in `data/field_plots/`), the 1° grid shapefile. |
| `02_downscaling_random_forest/` | 1.3, 4.1 (source E) | `RC_A_rf_grid_search.ipynb` runs the hyperparameter grid for the random-forest downscaling of Amax, k and m; `RC_A_rf_ensemble_downscaling.ipynb` trains the retained models on the calibration table (`sampled_predictors_hd.csv`: 1° parameters with the predictors of Table S1), predicts the 1-km and 100-m parameter maps and the per-pixel standard deviation across the ensemble (the source-E σ maps). | Python (scikit-learn, rioxarray, dask). |
| `03_growth_rate_carbon_accounting_uncertainty/` | 1.4–1.6, 2, 3, 4.2 | `growth_rate_accumulation_potential_and_figures.ipynb` computes the age-resolved growth rates, the 2020 accumulation, the current and unrealized stocks and the IPCC and literature comparisons from the 100-m parameter maps and the forest-age map, and draws the manuscript figures. `resum_engine.py` is the delta-method uncertainty engine (forest age + the combined A–E growth-rate term, three aggregation rules); `resum_ipcc_totals.py`, `resum_figures.py`, `resum_ms_figures.py` and `resum_numbers_sheet.py` produce the tables and figures of Methods Section 4.2 and Figures S13–S15. The `A_to_E` run of `resum_engine.py` reads a per-age-class inflation table for sources A–D (`inflation_by_ageclass.csv`); the scripts that produce that table are not part of this repository. | Python (rasterio, numpy). Inputs: parameter mean and σ rasters, forest-age mean and σ rasters, pixel-area and forest-cover rasters. |
| `06_manuscript_figures/` | Figures 1–3 | Scripts and summary data for the main figures. | Python. |

## data/

`field_plots/combined_field_data.csv` — the field-plot age–biomass table read by the 1° curve fitting in
`01_curve_fitting/` (Methods 1.1b, 1.2). 105,207 records in 1,777 1° cells, compiled from the
literature synthesis, the USFS forest inventory, Canada's permanent sample plots and the additional literature described
in Methods 1.1b.

| Column | Meaning |
| --- | --- |
| (first, unnamed) | row number |
| `lat`, `lon` | plot location, decimal degrees (WGS84) |
| `age` | stand age, years (0–389) |
| `biomass` | aboveground biomass, Mg ha⁻¹ (the scripts convert to carbon with a fraction of 0.47) |
| `id` | id of the 1° grid cell that holds the plot |
| `Type` | record type (`field data`) |

The script expects it at `<base_dir>/data/combined_field_data.csv`; set `base_dir` at the top of
`cr_growth_curve_fitting_1deg.R`.

The summary tables used by the figure scripts are in `code/06_manuscript_figures/Figure*/data/`. The global 100-m AGC
growth-rate map can be viewed and downloaded at https://ee-zliu.projects.earthengine.app/view/gr-viewer-100m-v2 ; the
curve-parameter layers are available from the corresponding author on request.

## Order of execution

1. `01` baseline fit (R) → 1° parameter table → `02` downscaling → 100-m parameter maps and σ maps.
2. `03` growth rates, accumulation, potentials; `resum_engine.py` → uncertainty tables.
3. `06` main figures from the summary tables.

## Declaration of generative AI use

Generative artificial intelligence (AI) tools were used solely to assist with code syntax checking and structural refinement. The underlying scientific methodology, analytical framework, and code implementation were developed by the authors. All AI-assisted modifications were critically reviewed and verified by the authors to ensure correctness and consistency with the intended analytical procedures. The authors retain full responsibility for the final code, scientific analyses, and interpretation of the results.
