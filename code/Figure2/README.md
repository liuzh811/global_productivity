# Figure 2 — Forest AGC accumulation in 2020

Spatial distribution of the 2020 gross aboveground-carbon (AGC) accumulation rate, its latitudinal pattern, and the global total partitioned by climate zone and forest-age class.

## Panels

| Panel | Script | Reads | Writes (`output/`) |
|---|---|---|---|
| (a) Global map of the 2020 AGC accumulation rate | `code/fig2a_map.py` | `growthrate_2020_mean.tif` | `fig2a_agc_accumulation_2020_map.png` |
| (b) Latitudinal profile with 90% CI | `code/fig2b_latitude_profile.py` | `growthrate_2020_by_latitude_ageclass.csv` | `fig2b_agc_accumulation_2020_latitude.png` |
| (c) Donut: climate zone (inner ring) × age class (outer ring) | `code/fig2c_donut.py` | `growthrate_2020_by_ecoregion_continent_ageclass.csv`, `global_totals.csv` | `fig2c_agc_accumulation_2020_donut.png` |
| Values quoted in the Results | `code/fig2_summary_stats.py` | `growthrate_2020_by_ecoregion_continent_ageclass.csv` | `fig2_summary_stats.csv` (and printed tables) |

Run all four from the package root with `bash run_all.sh`, or individually with `python Figure2/code/<script>.py`.

## How the values were computed

The 2020 accumulation rate of each 1-km forest pixel is the one-year carbon increment along its Chapman–Richards curve:

G₂₀₂₀ = C(t) − C(t − 1),  C(t) = 0.5 · Amax · (1 − e<sup>−kt</sup>)<sup>m</sup>

where t is the pixel's 2020 forest age and t − 1 is floored at 0. Uncertainty is propagated from forest age and from Amax, k and m by a first-order (delta-method) expansion. The per-pixel standard deviation is σ = √(c_age² + c_A² + c_k² + c_m²), where each c_s = (∂G/∂s) · σ_s.

## Data dictionary (`data/`)

### `growthrate_2020_mean.tif`
Single-band GeoTIFF on the 1-km global analysis grid. Value: mean 2020 AGC accumulation rate, Mg C ha⁻¹ yr⁻¹. Non-forest pixels are nodata. CRS, grid size, resolution and nodata value are recorded in `MANIFEST.csv`.

### `growthrate_2020_sd.tif`
Same grid. Value: per-pixel standard deviation σ of the rate, Mg C ha⁻¹ yr⁻¹; 90% CI half-width = 1.645 σ. Companion uncertainty layer (Supplementary Fig. S13); not read by the Figure 2 scripts.

### `growthrate_2020_by_latitude_ageclass.csv`
One row per 1° latitude band × forest-age class (rows with no forest are omitted).

| Column | Unit | Meaning |
|---|---|---|
| `lat_band` | degrees | 1° band, labelled by its southern edge (e.g. `-3` = 3° S–2° S; `10` = 10° N–11° N) |
| `age_class` | — | 2020 forest-age class from the pixel's mean age: `0-20`, `21-50`, `51-100`, `>100` years |
| `area_Mha` | Mha | Forest area in the group |
| `rate_mean_MgCha_yr` | Mg C ha⁻¹ yr⁻¹ | Area-weighted mean accumulation rate |
| `rate_sd_MgCha_yr` | Mg C ha⁻¹ yr⁻¹ | Source-coherent standard deviation of the mean rate |
| `flux_mean_PgC_yr` | Pg C yr⁻¹ | Total AGC accumulation in the group |
| `flux_sd_PgC_yr` | Pg C yr⁻¹ | Source-coherent standard deviation of the total, √(S_age² + S_A² + S_k² + S_m²) |
| `S_age_PgC`, `S_A_PgC`, `S_k_PgC`, `S_m_PgC` | Pg C yr⁻¹ | Signed area-weighted sums of the per-pixel uncertainty terms c_s for forest age, Amax, k and m |

### `growthrate_2020_by_ecoregion_continent_ageclass.csv`
One row per FAO Global Ecological Zone × continent × forest-age class. Columns as above, with `ecoregion` (FAO GEZ zone name) and `continent` in place of `lat_band`. Only pixels inside both a GEZ zone and a continent polygon are included, so totals re-summed from this file can be marginally below the all-pixel global total.

### `global_totals.csv`
The global headline value printed in the donut centre, computed over all forest pixels in the pixel-level run.

| Column | Meaning |
|---|---|
| `metric` | `agc_accumulation_2020` |
| `mean` | Global total, Pg C yr⁻¹ |
| `ci90` | Source-coherent 90% CI half-width, Pg C yr⁻¹ |
| `unit`, `note` | Unit and provenance |

### `MANIFEST.csv`
File name, size, SHA-256 checksum and a short content description for every file in `data/`.

## Aggregating the tables yourself

To pool rows (for example, all age classes in a latitude band, or all GEZ zones in a climate zone), sum `area_Mha`, `flux_mean_PgC_yr` and each `S_*_PgC` column across the rows first. Then compute sd = √(ΣS_age² + ΣS_A² + ΣS_k² + ΣS_m²) and 90% CI = 1.645 × sd. Do not add the `flux_sd_PgC_yr` values of different rows: that assumes full correlation across sources and overstates the interval. `code/fig2_summary_stats.py` implements this rule.

## Display choices

The map is block-averaged 10 × 10 pixels (~10 km) for display only. Its colour scale is categorical in 0.05 Mg C ha⁻¹ yr⁻¹ steps from 0 to 1.75, with values above 1.75 in the top class.

Climate zones group the FAO GEZ classes into Boreal, Temperate, Subtropical and Tropical; the mapping is listed at the top of `fig2c_donut.py`. Donut values are in Pg C yr⁻¹; outer-ring labels are suppressed for segments below 0.015 Pg C yr⁻¹.
