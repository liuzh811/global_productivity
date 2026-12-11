# Figure 3 — Current AGC stock and maximum unrealized AGC potential

(a) The trajectory-implied 2020 aboveground-carbon (AGC) stock of existing forests. (b) The maximum unrealized AGC potential, i.e. the additional AGC existing forests would hold on reaching their Chapman–Richards asymptote. Each panel has a donut inset by climate zone and forest-age class, and (b) carries the latitudinal profile of both quantities.

## Panels

| Panel | Script | Reads | Writes (`output/`) |
|---|---|---|---|
| (a), (b) Global maps | `code/fig3ab_maps.py` | `current_2020_AGBc_mean.tif`, `unrealized_max_AGBc_mean.tif` | `fig3a_current_2020_AGC_map.png`, `fig3b_unrealized_max_AGC_map.png` |
| Latitudinal profile (in b) | `code/fig3_latitude_profile.py` | `carbon_by_latitude_ageclass.csv` | `fig3_carbon_latitude_profile.png` |
| Donut insets (in a and b) | `code/fig3_donuts.py` | `carbon_by_biome_continent_ageclass.csv`, `global_totals.csv` | `fig3a_inset_donut_current_2020.png`, `fig3b_inset_donut_unrealized_max.png` |
| Values quoted in the Results | `code/fig3_summary_stats.py` | `carbon_by_biome_continent_ageclass.csv` | `fig3_summary_stats.csv` (and printed tables) |

Run all four from the package root with `bash run_all.sh`, or individually with `python Figure3/code/<script>.py`.

## How the values were computed

For each 1-km forest pixel with 2020 forest age t:

- Current (2020) AGC stock: C₂₀₂₀ = 0.5 · Amax · (1 − e<sup>−kt</sup>)<sup>m</sup>
- Maximum AGC stock: C_max = 0.5 · Amax
- Maximum unrealized AGC: U_max = C_max − C₂₀₂₀

Per-pixel uncertainty is propagated from forest age and from Amax, k and m by a first-order (delta-method) expansion.

For the aggregated tables, each input (forest age, Amax, k, m) was perturbed by ±1σ coherently across all pixels and the group total recomputed. The per-input half-ranges were then combined in quadrature, so each row's `sd_sys_PgC` treats each source as fully spatially correlated within itself and independent of the others.

File names keep the `AGBc` tag used by the processing pipeline; all values are AGC (AGC = 0.5 × AGB).

## Data dictionary (`data/`)

### `current_2020_AGBc_mean.tif`
Single-band GeoTIFF on the 1-km global analysis grid. Value: trajectory-implied 2020 AGC stock density, Mg C ha⁻¹. Non-forest pixels are nodata. CRS, grid size, resolution and nodata value are recorded in `MANIFEST.csv`.

### `unrealized_max_AGBc_mean.tif`
Same grid. Value: maximum unrealized AGC density, Mg C ha⁻¹.

### `current_2020_AGBc_sd.tif`, `unrealized_max_AGBc_sd.tif`
Same grid. Value: per-pixel standard deviation σ, Mg C ha⁻¹; 90% CI half-width = 1.645 σ. Companion uncertainty layers (Supplementary Figs S14–S15); not read by the Figure 3 scripts.

### `carbon_by_latitude_ageclass.csv`
One row per 1° latitude band × forest-age class × metric.

| Column | Unit | Meaning |
|---|---|---|
| `lat_band` | degrees | 1° band, labelled by its southern edge (e.g. `-3` = 3° S–2° S) |
| `age_class` | — | 2020 forest-age class from the pixel's mean age: `0-20`, `21-50`, `51-100`, `>100` years |
| `metric` | — | `current_2020` (2020 stock) or `unrealized_max` (maximum unrealized potential) |
| `mean_PgC` | Pg C | Total AGC in the group |
| `sd_sys_PgC` | Pg C | Systematic (source-coherent) standard deviation of the group total |
| `CIlo_PgC`, `CIhi_PgC` | Pg C | 90% CI bounds, mean ∓ 1.645 × sd; the lower bound is floored at 0 |

Figure 3 uses the rows with `metric` = `current_2020` and `unrealized_max`. Any other `metric` values in the file (for example `unrealized_2050`) are not used by these scripts.

### `carbon_by_biome_continent_ageclass.csv`
One row per FAO Global Ecological Zone × continent × forest-age class × metric.

| Column | Unit | Meaning |
|---|---|---|
| `gez_name` | — | FAO GEZ zone name |
| `gez_abbrev` | — | Zone abbreviation used in the figures (defined in the Extended Data Fig. 1 caption) |
| `continent` | — | Continent |
| `age_class`, `metric`, `mean_PgC`, `sd_sys_PgC` | | As above |

Only pixels inside both a GEZ zone and a continent polygon are included.

### `global_totals.csv`
The global headline values printed in the donut centres, computed over all forest pixels in the pixel-level run.

| Column | Meaning |
|---|---|
| `metric` | `current_2020` or `unrealized_max` |
| `mean` | Global total, Pg C |
| `ci90` | Source-coherent 90% CI half-width, Pg C |
| `unit`, `note` | Unit and provenance |

### `MANIFEST.csv`
File name, size, SHA-256 checksum and a short content description for every file in `data/`.

## Aggregating the tables yourself

These tables carry one combined systematic sd per row rather than the per-source terms, so pooled uncertainty can only be bracketed.

- Summing `sd_sys_PgC` across rows gives the conservative, fully correlated bound. This is used in the latitudinal panel and is the default in `fig3_summary_stats.py`.
- Taking √(Σ sd²) gives the independent lower bound (`CI_AGG = "quadrature"`).

The source-coherent value lies between the two; for the global totals it is given in `global_totals.csv`.

## Display choices

Maps are block-averaged 5 × 5 pixels (~5 km) for display only. Each map uses a continuous YlGn scale from 0 to its own 98th percentile; the script prints the value used.

Climate zones group the FAO GEZ classes into Boreal, Temperate, Subtropical and Tropical; the mapping is listed at the top of `fig3_donuts.py`. Donut values are in Pg C at one decimal place; outer-ring labels are suppressed for segments below 1% of the total.
