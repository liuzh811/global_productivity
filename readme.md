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
| `01_curve_fitting_and_uncertainty_AD/` | 1.1, 1.2, 4.1 (sources A–D) | `cr_growth_uncertainty_A_D_v5_fast_serial.R` fits the Chapman–Richards curve in every 1° cell from the remote-sensing age–biomass pairs, the field plots and the old-forest sample (the baseline run reproduces the published 1° parameters), then reruns the fits under the perturbation experiments of sources A (input AGB rescaled), B (disturbance year shifted), C (bootstrap of the binned data) and D (field-plot subsample). `quantify_AE_uncertainty_by_biome_continent_age_v5_readStart_fix.R` pools the relative changes by biome × continent × age class and combines them with source E into the variance shares of Table S4 and Figure S6. `combine_A_D_with_E_RF_sigma_uncertainty.R` builds the per-age-class inflation factors used by the carbon-stock propagation. `plot_*.R` draw the diagnostic figures. | R (data.table, dplyr, minpack.lm, sf). Inputs: `rs_data_35_with_location.csv`, `old_forest_all_new_with_location.csv`, `combined_field_data.csv` (in `data/field_plots/`), the 1° grid shapefile. |
| `02_downscaling_random_forest/` | 1.3, 4.1 (source E) | `RC_A_rf_grid_search.ipynb` runs the hyperparameter grid for the random-forest downscaling of Amax, k and m; `RC_A_rf_ensemble_downscaling.ipynb` trains the retained models on the calibration table (`sampled_predictors_hd.csv`: 1° parameters with the predictors of Table S1), predicts the 1-km and 100-m parameter maps and the per-pixel standard deviation across the ensemble (the source-E σ maps). | Python (scikit-learn, rioxarray, dask). |
| `03_growth_rate_carbon_accounting_uncertainty/` | 1.4–1.6, 2, 3, 4.2 | `growth_rate_accumulation_potential_and_figures.ipynb` computes the age-resolved growth rates, the 2020 accumulation, the current and unrealized stocks and the IPCC and literature comparisons from the 100-m parameter maps and the forest-age map, and draws the manuscript figures. `resum_engine.py` is the delta-method uncertainty engine (forest age + the combined A–E growth-rate term, three aggregation rules); `resum_ipcc_totals.py`, `resum_figures.py`, `resum_ms_figures.py` and `resum_numbers_sheet.py` produce the tables and figures of Methods Section 4.2 and Figures S13–S15. | Python (rasterio, numpy). Inputs: parameter mean and σ rasters, forest-age mean and σ rasters, pixel-area and forest-cover rasters. |
| `06_manuscript_figures/` | Figures 1–3 | Scripts and summary data for the main figures. | Python. |

## data/

`field_plots/combined_field_data.csv` — the field-plot age–biomass table read by the 1° curve fitting in
`01_curve_fitting_and_uncertainty_AD/` (Methods 1.1b, 1.2). 105,207 records in 1,777 1° cells, compiled from the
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
`cr_growth_uncertainty_A_D_v5_fast_serial.R`.

The summary tables used by the figure scripts are in `code/06_manuscript_figures/Figure*/data/`. The global 100-m AGC
growth-rate map can be viewed and downloaded at https://ee-zliu.projects.earthengine.app/view/gr-viewer-100m-v2 ; the
curve-parameter layers are available from the corresponding author on request.

## Order of execution

1. `01` baseline fit (R) → 1° parameter table → `02` downscaling → 100-m parameter maps and σ maps.
2. `03` growth rates, accumulation, potentials; `resum_engine.py` with the A–D inflation table from `01` → uncertainty tables.
3. `06` main figures from the summary tables.
