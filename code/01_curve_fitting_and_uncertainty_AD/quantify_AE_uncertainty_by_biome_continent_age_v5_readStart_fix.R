# ============================================================
# Quantify A-E uncertainty by biome x continent x growth-age metric
# ============================================================
# Purpose:
#   Summarize how uncertainty sources A-E affect AGB growth-rate metrics
#   for each combination of forest biome, continent, and growth-age class.
#
# Important:
#   This script does NOT require a forest-age raster.
#   Here, "forest age" means the growth-rate metric interval:
#     G_0_20, G_20_100, G_100_200, G_100_300, and G_peak.
#
# Inputs:
#   1) A-D uncertainty CSV outputs from v5_fast_serial.R
#   2) RF downscaling mean and 1-sigma parameter rasters for A, k, m
#   3) 1-degree grid shapefile used for A-D fitting
#   4) biome and continent shapefiles
#
# Outputs:
#   CSV tables and figures summarizing:
#     - source-specific uncertainty magnitude by biome x continent x age metric
#     - relative importance of A-E by biome x continent x age metric
#     - combined A-E uncertainty by biome x continent x age metric
#
# Author: ChatGPT for Zhihua Liu
# ============================================================

# -----------------------------
# 0. Libraries
# -----------------------------
required_pkgs <- c(
  "sf", "terra", "dplyr", "tidyr", "readr", "ggplot2", "stringr", "forcats", "purrr"
)

for (p in required_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

library(sf)
library(terra)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(stringr)
library(forcats)
library(purrr)

terraOptions(tempdir = "E:/zhihua/modis_data/tmp2")

# Use planar GEOS operations for these global-but-simple overlay tasks.
# This avoids s2 errors from invalid polygon loops in some GEZ shapefiles
# (for example: "Loop ... is not valid: Edge ... crosses edge ...").
suppressWarnings(sf::sf_use_s2(FALSE))

repair_sf_geometry <- function(x, label = "sf object") {
  message_time("Repairing geometry: ", label)

  # Drop Z/M dimensions if present.
  x <- suppressWarnings(sf::st_zm(x, drop = TRUE, what = "ZM"))

  # Make valid and remove empty geometries.
  x <- suppressWarnings(sf::st_make_valid(x))

  # A zero-width buffer often repairs lingering self-intersections for GEOS operations.
  # With s2 disabled this is handled as planar geometry, which is acceptable here for
  # point-in-polygon assignment and zonal summaries.
  x <- suppressWarnings(sf::st_buffer(x, 0))
  x <- x[!sf::st_is_empty(x), ]

  # If a repair produced geometry collections, keep polygon components.
  geom_type <- unique(as.character(sf::st_geometry_type(x)))
  if (any(geom_type %in% c("GEOMETRYCOLLECTION", "MULTISURFACE"))) {
    x <- suppressWarnings(sf::st_collection_extract(x, "POLYGON"))
    x <- x[!sf::st_is_empty(x), ]
  }

  x
}

assign_points_to_polygon_attr <- function(points_sf, polygons_sf, attr_col, label = "polygons") {
  if (!"id" %in% names(points_sf)) stop("points_sf must contain an 'id' column.", call. = FALSE)
  if (!attr_col %in% names(polygons_sf)) stop("attr_col not found in polygons_sf: ", attr_col, call. = FALSE)

  polygons_sf <- repair_sf_geometry(polygons_sf, label)
  points_use <- sf::st_transform(points_sf, sf::st_crs(polygons_sf))

  # st_intersects is more tolerant than st_join for this case and avoids the s2 loop error.
  hits <- suppressWarnings(sf::st_intersects(points_use, polygons_sf, sparse = TRUE))

  value <- rep(NA_character_, length(hits))
  n_multi <- 0L

  for (ii in seq_along(hits)) {
    if (length(hits[[ii]]) > 0) {
      if (length(hits[[ii]]) > 1) n_multi <- n_multi + 1L
      value[ii] <- as.character(polygons_sf[[attr_col]][hits[[ii]][1]])
    }
  }

  if (n_multi > 0) {
    message_time("Note: ", n_multi, " grid points intersected multiple ", label, "; using the first match.")
  }

  tibble::tibble(
    id = as.character(points_use$id),
    !!attr_col := value
  )
}

# -----------------------------
# 1. User settings
# -----------------------------

# Main output directory from v5_fast_serial.R
out_dir <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d/results_uncertainty_A_D"

# 1-degree grid shapefile used in baseline/A-D fitting.
# EDIT THIS PATH.
path_grid_1d <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d/data/1d_grid/grid_world_1.shp"
grid_id_col <- "id"

# Biome and continent shapefiles.
path_biome <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d/data/CompareWithSusan/gez2010/gez_2010_wgs84_simplified.shp"
path_continent <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d/data_to_wenhua/continent/continent.shp"

# Set to NA_character_ to auto-detect.
# For your GEZ shapefile, this is often "gez_name", "gez2010", "gez_name", or "name".
biome_name_col <- NA_character_
continent_name_col <- NA_character_

selected_biomes <- c(
  "Boreal coniferous forest", "Boreal mountain system", "Boreal tundra woodland",
  "Subtropical dry forest", "Subtropical humid forest", "Subtropical mountain system",
  "Temperate continental forest", "Temperate mountain system", "Temperate oceanic forest",
  "Tropical dry forest", "Tropical moist forest", "Tropical mountain system", "Tropical rainforest"
)

selected_continents <- c("Asia", "North America", "Europe", "Africa", "South America", "Australia")

# RF parameter uncertainty rasters.
rf_dir <- file.path(out_dir, "CR_map_uncertainity")

path_A_mean  <- file.path(rf_dir, "a100_combined_to_gcs_treecover2000_v6_cog_crop_agg_1000m.tif")
path_k_mean  <- file.path(rf_dir, "k100_combined_to_gcs_treecover2000_v6_cog_crop_agg_1000m.tif")
path_m_mean  <- file.path(rf_dir, "m100_combined_to_gcs_treecover2000_v8_cog_crop_agg_1000m.tif")

path_A_sigma <- file.path(rf_dir, "a100_combined_to_gcs_treecover2000_uncertainty_Uint16_v6_cog_agg_1000m.tif")
path_k_sigma <- file.path(rf_dir, "k100_combined_to_gcs_treecover2000_uncertainty_Uint16_v6_cog_agg_1000m.tif")
path_m_sigma <- file.path(rf_dir, "m100_combined_to_gcs_treecover2000_uncertainty_Uint16_v8_cog_agg_1000m.tif")

# Scale factors for mean and sigma rasters.
scale_A <- 0.1
scale_k <- 0.0001
scale_m <- 0.001

# Must match the carbon fraction used in v5_fast_serial.R for A-D.
carbon_fraction <- 0.5

# If baseline growth metric is nearly zero, relative uncertainty can explode.
# Values with absolute baseline metric <= this threshold are set to NA for relative E summaries.
min_abs_growth <- 1e-6

# For G_peak from RF sigma rasters, use an analytical approximation to the instantaneous peak growth.
# This is much faster than computing annual growth for 0-150 years.
# For m <= 1, analytical peak is undefined, so those pixels become NA for G_peak_E.
include_peak_E <- TRUE

# Output folders.
summary_dir <- file.path(out_dir, "uncertainty_A_E_by_biome_continent_age")
fig_dir <- file.path(summary_dir, "figures")
table_dir <- file.path(summary_dir, "tables")
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 2. Helper functions
# -----------------------------

message_time <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
}

read_first_existing_csv <- function(out_dir, candidates, required = TRUE, label = "file") {
  paths <- file.path(out_dir, candidates)
  existing <- paths[file.exists(paths)]
  if (length(existing) == 0) {
    if (required) {
      stop("Required ", label, " not found. Tried:\n", paste(paths, collapse = "\n"), call. = FALSE)
    } else {
      warning("Optional ", label, " not found. Tried:\n", paste(paths, collapse = "\n"))
      return(tibble())
    }
  }
  message_time("Reading ", label, ": ", basename(existing[1]))
  readr::read_csv(existing[1], show_col_types = FALSE)
}

check_file <- function(path, label = path) {
  if (!file.exists(path)) stop("Missing ", label, ": ", path, call. = FALSE)
}

sanitize <- function(x) {
  x <- as.character(x)
  x <- stringr::str_replace_all(x, "[^A-Za-z0-9]+", "_")
  x <- stringr::str_replace_all(x, "(^_+|_+$)", "")
  x
}

auto_find_name_col <- function(sf_obj, preferred, selected_values, object_label) {
  nm <- names(sf_obj)
  if (!is.na(preferred) && preferred %in% nm) return(preferred)

  candidates <- c(
    "gez_name", "GEZ_NAME", "gezname", "GEZNAME", "gez2010", "GEZ2010",
    "name", "NAME", "Name", "biome", "Biome", "BIOME",
    "continent", "Continent", "CONTINENT", "CONTINEN", "CNTRY_NAME"
  )
  candidates <- candidates[candidates %in% nm]

  # First try exact overlap with selected values.
  for (cc in candidates) {
    vals <- as.character(sf_obj[[cc]])
    overlap <- sum(vals %in% selected_values, na.rm = TRUE)
    if (overlap > 0) {
      message_time("Auto-detected ", object_label, " name column: ", cc, " | overlap=", overlap)
      return(cc)
    }
  }

  # Then try fuzzy matching after lowercase trim.
  selected_l <- stringr::str_to_lower(stringr::str_trim(selected_values))
  for (cc in candidates) {
    vals_l <- stringr::str_to_lower(stringr::str_trim(as.character(sf_obj[[cc]])))
    overlap <- sum(vals_l %in% selected_l, na.rm = TRUE)
    if (overlap > 0) {
      message_time("Auto-detected ", object_label, " name column by lowercase match: ", cc, " | overlap=", overlap)
      return(cc)
    }
  }

  stop(
    "Could not auto-detect ", object_label, " name column. Available columns are:\n",
    paste(nm, collapse = ", "),
    "\nSet the correct column using biome_name_col or continent_name_col.",
    call. = FALSE
  )
}

standardize_source_label <- function(x) {
  dplyr::case_when(
    x %in% c("AGB_scalar", "A_AGB_scalar", "A_AGB_uncertainty") ~ "A_AGB",
    x %in% c("B_age_shift", "disturbance_year", "B_disturbance_year") ~ "B_age",
    x %in% c("C_model_fitting", "model_fitting") ~ "C_model_fitting",
    x %in% c("D_field_subsample", "field_sampling_bias", "D_field_bias") ~ "D_field_bias",
    x %in% c("E_RF_downscaling", "E_RF_sigma") ~ "E_RF_downscaling",
    TRUE ~ as.character(x)
  )
}

source_nice <- c(
  "A_AGB" = "A. AGB",
  "B_age" = "B. Disturbance year",
  "C_model_fitting" = "C. Model fitting",
  "D_field_bias" = "D. Field data bias",
  "E_RF_downscaling" = "E. RF downscaling"
)

metric_info <- tibble::tribble(
  ~metric_col,           ~metric,       ~forest_age_class, ~metric_label,             ~t1,  ~t2,
  "d_G_0_20_pct",        "G_0_20",      "0-20",           "0-20 yr",                 0,   20,
  "d_G_20_100_pct",      "G_20_100",    "20-100",         "20-100 yr",               20,  100,
  "d_G_100_200_pct",     "G_100_200",   "100-200",        "100-200 yr",              100, 200,
  "d_G_100_300_pct",     "G_100_300",   "100-300",        ">100 yr (100-300)",       100, 300,
  "d_G_peak_pct",        "G_peak",      "peak",           "Peak growth",             NA,  NA
)

# CR growth metric functions for terra rasters.
cr_agb <- function(A, k, m, t) {
  A * (1 - exp(-k * t))^m
}

cr_interval_growth <- function(A, k, m, t1, t2, carbon_fraction = 0.47) {
  carbon_fraction * (cr_agb(A, k, m, t2) - cr_agb(A, k, m, t1)) / (t2 - t1)
}

cr_peak_growth_analytic <- function(A, k, m, carbon_fraction = 0.47) {
  # Instantaneous derivative peak for CR curve when m > 1.
  # g_peak = C * A * k * ((m - 1) / m)^(m - 1)
  m_ok <- terra::ifel(m > 1 & k > 0 & A > 0, m, NA)
  carbon_fraction * A * k * ((m_ok - 1) / m_ok)^(m_ok - 1)
}

safe_lower_param <- function(x, sigma, lower) {
  terra::ifel(x - sigma < lower, lower, x - sigma)
}

safe_rel_sd_pct <- function(sigma_abs, baseline_abs, min_abs_growth = 1e-6) {
  terra::ifel(abs(baseline_abs) <= min_abs_growth, NA, 100 * sigma_abs / abs(baseline_abs))
}

make_strata_polygons <- function(biome_sf, continent_sf) {
  # Robust biome x continent overlay.
  biome_sf <- repair_sf_geometry(biome_sf, "selected biome polygons")
  continent_sf <- repair_sf_geometry(continent_sf, "selected continent polygons")
  continent_sf <- sf::st_transform(continent_sf, sf::st_crs(biome_sf))

  message_time("Intersecting selected biome and continent polygons")

  strata <- tryCatch({
    suppressWarnings(
      sf::st_intersection(
        biome_sf %>% select(biome_name),
        continent_sf %>% select(continent_name)
      )
    )
  }, error = function(e) {
    message_time("st_intersection failed after repair. Trying one more buffer(0) repair. Error: ", conditionMessage(e))

    biome2 <- suppressWarnings(sf::st_buffer(sf::st_make_valid(biome_sf), 0))
    cont2  <- suppressWarnings(sf::st_buffer(sf::st_make_valid(continent_sf), 0))

    suppressWarnings(
      sf::st_intersection(
        biome2 %>% select(biome_name),
        cont2 %>% select(continent_name)
      )
    )
  })

  strata <- strata %>%
    mutate(
      biome_name = as.character(biome_name),
      continent_name = as.character(continent_name),
      strata_name = paste(biome_name, continent_name, sep = " | "),
      strata_id = dplyr::row_number()
    ) %>%
    filter(!sf::st_is_empty(geometry))

  # Keep polygonal pieces only if any geometry collections remain.
  if (any(as.character(sf::st_geometry_type(strata)) %in% c("GEOMETRYCOLLECTION", "MULTISURFACE"))) {
    strata <- suppressWarnings(sf::st_collection_extract(strata, "POLYGON"))
    strata <- strata[!sf::st_is_empty(strata), ]
  }

  strata
}

# -----------------------------
# 3. Read and prepare biome / continent polygons
# -----------------------------

message_time("Reading biome and continent shapefiles")
check_file(path_biome, "biome shapefile")
check_file(path_continent, "continent shapefile")

biome_sf_raw <- sf::st_read(path_biome, quiet = TRUE)
continent_sf_raw <- sf::st_read(path_continent, quiet = TRUE)

biome_col <- auto_find_name_col(biome_sf_raw, biome_name_col, selected_biomes, "biome")
continent_col <- auto_find_name_col(continent_sf_raw, continent_name_col, selected_continents, "continent")

biome_sf <- biome_sf_raw %>%
  mutate(biome_name = as.character(.data[[biome_col]])) %>%
  filter(biome_name %in% selected_biomes) %>%
  select(biome_name)

continent_sf <- continent_sf_raw %>%
  mutate(continent_name = as.character(.data[[continent_col]])) %>%
  filter(continent_name %in% selected_continents) %>%
  select(continent_name)

if (nrow(biome_sf) == 0) stop("No selected biomes found in biome shapefile. Check biome_name_col and selected_biomes.")
if (nrow(continent_sf) == 0) stop("No selected continents found in continent shapefile. Check continent_name_col and selected_continents.")

# Repair selected polygons immediately so all later overlay/rasterize steps use valid geometry.
biome_sf <- repair_sf_geometry(biome_sf, "selected biome shapefile")
continent_sf <- repair_sf_geometry(continent_sf, "selected continent shapefile")

# -----------------------------
# 4. Attach biome and continent to 1-degree grid IDs for A-D
# -----------------------------

message_time("Assigning biome and continent to 1-degree grid cells")
check_file(path_grid_1d, "1-degree grid shapefile")
grid_1d <- sf::st_read(path_grid_1d, quiet = TRUE)

if (!grid_id_col %in% names(grid_1d)) {
  stop("grid_id_col = '", grid_id_col, "' not found in grid shapefile. Available columns:\n", paste(names(grid_1d), collapse = ", "), call. = FALSE)
}

grid_1d <- grid_1d %>% mutate(id = as.character(.data[[grid_id_col]]))

# Repair grid geometry and create one interior point per 1-degree grid cell.
# Do this in Web Mercator before returning to WGS84 to avoid longitude/latitude warnings.
grid_1d <- repair_sf_geometry(grid_1d, "1-degree grid shapefile")
grid_pts <- suppressWarnings(
  sf::st_transform(
    sf::st_point_on_surface(sf::st_transform(grid_1d, 3857)),
    sf::st_crs(biome_sf)
  )
)

biome_join <- assign_points_to_polygon_attr(
  points_sf = grid_pts %>% select(id),
  polygons_sf = biome_sf,
  attr_col = "biome_name",
  label = "biome polygons"
)

continent_join <- assign_points_to_polygon_attr(
  points_sf = grid_pts %>% select(id),
  polygons_sf = continent_sf,
  attr_col = "continent_name",
  label = "continent polygons"
)

grid_strata <- biome_join %>%
  full_join(continent_join, by = "id") %>%
  filter(!is.na(biome_name), !is.na(continent_name)) %>%
  distinct(id, biome_name, continent_name)

message_time("1-degree grid cells assigned to selected biome-continent strata: ", nrow(grid_strata))
write_csv(grid_strata, file.path(table_dir, "grid_1d_biome_continent_assignment.csv"))

# -----------------------------
# 5. Load A-D relative-change outputs and summarize by biome x continent x metric
# -----------------------------

message_time("Loading A-D uncertainty relative-change files")

A_scalar_change <- read_first_existing_csv(
  out_dir,
  c("A_AGB_scalar_relative_change_vs_baseline.csv", "A_scalar_relative_change_vs_baseline.csv"),
  required = TRUE,
  label = "A scalar relative change"
)

B_age_change <- read_first_existing_csv(
  out_dir,
  c("B_age_shift_relative_change_vs_baseline.csv", "B_disturbance_year_relative_change_vs_baseline.csv"),
  required = TRUE,
  label = "B age relative change"
)

C_fit_change <- read_first_existing_csv(
  out_dir,
  c("C_model_fitting_relative_change_vs_baseline.csv"),
  required = TRUE,
  label = "C model-fitting relative change"
)

D_field_change <- read_first_existing_csv(
  out_dir,
  c("D_field_subsample_relative_change_vs_baseline.csv", "D_field_bias_relative_change_vs_baseline.csv"),
  required = TRUE,
  label = "D field relative change"
)

ad_change <- bind_rows(
  A_scalar_change,
  B_age_change,
  C_fit_change,
  D_field_change
) %>%
  mutate(
    id = as.character(id),
    source = standardize_source_label(uncertainty_source)
  ) %>%
  left_join(grid_strata, by = "id") %>%
  filter(!is.na(biome_name), !is.na(continent_name))

metric_cols_present <- intersect(metric_info$metric_col, names(ad_change))
if (length(metric_cols_present) == 0) {
  stop("No relative-change metric columns found in A-D files. Expected one or more of:\n", paste(metric_info$metric_col, collapse = ", "), call. = FALSE)
}

ad_change_long <- ad_change %>%
  select(id, scenario, uncertainty_source, source, biome_name, continent_name, all_of(metric_cols_present)) %>%
  pivot_longer(
    cols = all_of(metric_cols_present),
    names_to = "metric_col",
    values_to = "rel_change_pct"
  ) %>%
  left_join(metric_info, by = "metric_col") %>%
  filter(is.finite(rel_change_pct)) %>%
  mutate(
    source_label = recode(source, !!!source_nice),
    source_label = factor(source_label, levels = source_nice),
    biome_name = factor(biome_name, levels = selected_biomes),
    continent_name = factor(continent_name, levels = selected_continents)
  )

ad_summary <- ad_change_long %>%
  group_by(source, source_label, biome_name, continent_name, metric, forest_age_class, metric_label) %>%
  summarise(
    n_grid_scenario = n(),
    n_grid = n_distinct(id),
    n_scenario = n_distinct(scenario),
    mean_rel_change_pct = mean(rel_change_pct, na.rm = TRUE),
    median_rel_change_pct = median(rel_change_pct, na.rm = TRUE),
    median_abs_rel_change_pct = median(abs(rel_change_pct), na.rm = TRUE),
    sd_rel_change_pct = sd(rel_change_pct, na.rm = TRUE),
    var_rel_change_pct2 = var(rel_change_pct, na.rm = TRUE),
    p025_rel_change_pct = quantile(rel_change_pct, 0.025, na.rm = TRUE),
    p25_rel_change_pct = quantile(rel_change_pct, 0.25, na.rm = TRUE),
    p75_rel_change_pct = quantile(rel_change_pct, 0.75, na.rm = TRUE),
    p975_rel_change_pct = quantile(rel_change_pct, 0.975, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    rel_sd_pct_from_var = sqrt(var_rel_change_pct2),
    rel95_width_pct_from_var = 2 * 1.96 * rel_sd_pct_from_var
  )

write_csv(ad_change_long, file.path(table_dir, "AD_relative_change_long_by_biome_continent_age.csv"))
write_csv(ad_summary, file.path(table_dir, "AD_source_effect_summary_by_biome_continent_age.csv"))

# -----------------------------
# 6. Calculate E RF-downscaling uncertainty by biome x continent x metric
# -----------------------------

message_time("Preparing E RF-downscaling uncertainty rasters")
for (p in c(path_A_mean, path_k_mean, path_m_mean, path_A_sigma, path_k_sigma, path_m_sigma)) check_file(p)

A_mean  <- terra::rast(path_A_mean)  * scale_A
k_mean  <- terra::rast(path_k_mean)  * scale_k
m_mean  <- terra::rast(path_m_mean)  * scale_m
A_sigma <- terra::rast(path_A_sigma) * scale_A
k_sigma <- terra::rast(path_k_sigma) * scale_k
m_sigma <- terra::rast(path_m_sigma) * scale_m

names(A_mean) <- "A_mean"
names(k_mean) <- "k_mean"
names(m_mean) <- "m_mean"
names(A_sigma) <- "A_sigma"
names(k_sigma) <- "k_sigma"
names(m_sigma) <- "m_sigma"

# Align rasters if needed.
# This assumes all parameter rasters are already in the same CRS/resolution; resampling is nearest/bilinear as appropriate.
template <- A_mean
if (!terra::compareGeom(template, k_mean, stopOnError = FALSE)) k_mean <- terra::resample(k_mean, template, method = "bilinear")
if (!terra::compareGeom(template, m_mean, stopOnError = FALSE)) m_mean <- terra::resample(m_mean, template, method = "bilinear")
if (!terra::compareGeom(template, A_sigma, stopOnError = FALSE)) A_sigma <- terra::resample(A_sigma, template, method = "bilinear")
if (!terra::compareGeom(template, k_sigma, stopOnError = FALSE)) k_sigma <- terra::resample(k_sigma, template, method = "bilinear")
if (!terra::compareGeom(template, m_sigma, stopOnError = FALSE)) m_sigma <- terra::resample(m_sigma, template, method = "bilinear")

# Build biome-continent strata polygons and rasterize them to RF raster template.
# Memory-safe version: the original terra::zonal workflow can allocate very large
# intermediate rasters. Here we rasterize the biome-continent strata once, then
# read A/k/m mean and sigma rasters block-by-block and accumulate zonal means.
message_time("Building biome-continent strata raster for E uncertainty summaries")

terra_tmp_dir <- file.path(summary_dir, "terra_tmp")
dir.create(terra_tmp_dir, recursive = TRUE, showWarnings = FALSE)
terra::terraOptions(tempdir = terra_tmp_dir, memfrac = 0.45, progress = 1)

# Smaller block sizes are safer on Windows. If this is still slow but memory is fine,
# increase to 50 or 100. If memory errors continue, reduce to 10.
E_block_nrows <- 25
E_progress_every_blocks <- 100

strata_sf <- make_strata_polygons(
  sf::st_transform(biome_sf, terra::crs(template)),
  sf::st_transform(continent_sf, terra::crs(template))
)

strata_vect <- terra::vect(strata_sf)
zone_path <- file.path(summary_dir, "biome_continent_strata_id_1km.tif")
zone_r <- terra::rasterize(
  strata_vect,
  template,
  field = "strata_id",
  touches = TRUE,
  filename = zone_path,
  overwrite = TRUE,
  datatype = "INT2U",
  gdal = c("COMPRESS=LZW")
)
names(zone_r) <- "strata_id"

strata_lookup <- strata_sf %>%
  sf::st_drop_geometry() %>%
  select(strata_id, biome_name, continent_name, strata_name) %>%
  mutate(strata_id = as.integer(strata_id))
write_csv(strata_lookup, file.path(table_dir, "biome_continent_strata_lookup.csv"))

# Build one aligned stack. Values will be read block-by-block; no full raster is loaded.
param_zone_stack <- c(A_mean, k_mean, m_mean, A_sigma, k_sigma, m_sigma, zone_r)
names(param_zone_stack) <- c("A_mean", "k_mean", "m_mean", "A_sigma", "k_sigma", "m_sigma", "strata_id")

# Vector versions of CR functions for block processing.
cr_agb_vec <- function(A, k, m, t) {
  A * (1 - exp(-k * t))^m
}

cr_interval_growth_vec <- function(A, k, m, t1, t2, carbon_fraction = 0.47) {
  carbon_fraction * (cr_agb_vec(A, k, m, t2) - cr_agb_vec(A, k, m, t1)) / (t2 - t1)
}

cr_peak_growth_analytic_vec <- function(A, k, m, carbon_fraction = 0.47) {
  out <- rep(NA_real_, length(A))
  ok <- is.finite(A) & is.finite(k) & is.finite(m) & A > 0 & k > 0 & m > 1
  out[ok] <- carbon_fraction * A[ok] * k[ok] * ((m[ok] - 1) / m[ok])^(m[ok] - 1)
  out
}

safe_lower_param_vec <- function(x, sigma, lower) {
  pmax(lower, x - sigma)
}

accumulate_mean <- function(sum_vec, count_vec, value, zone_index, n_zone) {
  good <- is.finite(value) & !is.na(zone_index) & zone_index >= 1 & zone_index <= n_zone
  if (!any(good)) return(list(sum = sum_vec, count = count_vec))
  idx <- zone_index[good]
  val <- value[good]
  sum_add <- rowsum(val, group = idx, reorder = FALSE)
  sum_vec[as.integer(rownames(sum_add))] <- sum_vec[as.integer(rownames(sum_add))] + as.numeric(sum_add[, 1])
  count_vec <- count_vec + tabulate(idx, nbins = n_zone)
  list(sum = sum_vec, count = count_vec)
}

mean_from_sum_count <- function(sum_vec, count_vec) {
  out <- rep(NA_real_, length(sum_vec))
  ok <- count_vec > 0
  out[ok] <- sum_vec[ok] / count_vec[ok]
  out
}

calc_E_for_metric <- function(metric, t1 = NA, t2 = NA) {
  message_time("Calculating E RF uncertainty for metric with block processing: ", metric)

  n_zone <- nrow(strata_lookup)
  zone_ids <- strata_lookup$strata_id
  max_zone_id <- max(zone_ids, na.rm = TRUE)

  # Accumulators are indexed by strata_id, not by row position. This is robust even if
  # strata IDs are not exactly 1:n.
  sum_f0 <- count_f0 <- rep(0, max_zone_id)
  sum_sigma <- count_sigma <- rep(0, max_zone_id)
  sum_rel_sd <- count_rel_sd <- rep(0, max_zone_id)
  sum_rel_var <- count_rel_var <- rep(0, max_zone_id)
  sum_A_imp <- count_A_imp <- rep(0, max_zone_id)
  sum_k_imp <- count_k_imp <- rep(0, max_zone_id)
  sum_m_imp <- count_m_imp <- rep(0, max_zone_id)

  # terra::readValues() in block mode needs the raster file handle to be opened
  # explicitly on some systems/terra versions. IMPORTANT: do not assign the
  # return value of readStart() to a new object. In some terra versions,
  # readStart() returns a status/object that does not preserve nrow() correctly.
  # Keep using param_zone_stack for nrow() and readValues().
  terra::readStart(param_zone_stack)
  on.exit({
    try(terra::readStop(param_zone_stack), silent = TRUE)
  }, add = TRUE)

  n_rows <- as.integer(terra::nrow(param_zone_stack))[1]
  if (length(n_rows) != 1 || is.na(n_rows) || n_rows <= 0) {
    stop("Could not determine the number of rows in param_zone_stack.")
  }

  block_starts <- seq.int(from = 1L, to = n_rows, by = as.integer(E_block_nrows))
  n_blocks <- length(block_starts)

  t_start <- Sys.time()

  for (bb in seq_along(block_starts)) {
    row1 <- block_starts[bb]
    nr <- min(E_block_nrows, n_rows - row1 + 1L)

    vals <- terra::readValues(param_zone_stack, row = row1, nrows = nr, mat = TRUE)
    if (is.null(vals) || nrow(vals) == 0) next
    colnames(vals) <- names(param_zone_stack)

    z <- as.integer(vals[, "strata_id"])
    keep <- !is.na(z) & z > 0
    if (!any(keep)) {
      rm(vals)
      if (bb %% E_progress_every_blocks == 0 || bb == n_blocks) gc(FALSE)
      next
    }

    A  <- vals[keep, "A_mean"]
    k  <- vals[keep, "k_mean"]
    m  <- vals[keep, "m_mean"]
    sA <- vals[keep, "A_sigma"]
    sk <- vals[keep, "k_sigma"]
    sm <- vals[keep, "m_sigma"]
    z  <- z[keep]

    base_ok <- is.finite(A) & is.finite(k) & is.finite(m) & is.finite(sA) & is.finite(sk) & is.finite(sm) &
      A > 0 & k > 0 & m > 0 & sA >= 0 & sk >= 0 & sm >= 0

    if (any(base_ok)) {
      A <- A[base_ok]; k <- k[base_ok]; m <- m[base_ok]
      sA <- sA[base_ok]; sk <- sk[base_ok]; sm <- sm[base_ok]
      z <- z[base_ok]

      if (metric == "G_peak") {
        if (!isTRUE(include_peak_E)) return(tibble())
        f0   <- cr_peak_growth_analytic_vec(A, k, m, carbon_fraction)
        f_Ap <- cr_peak_growth_analytic_vec(A + sA, k, m, carbon_fraction)
        f_Am <- cr_peak_growth_analytic_vec(safe_lower_param_vec(A, sA, 0), k, m, carbon_fraction)
        f_kp <- cr_peak_growth_analytic_vec(A, k + sk, m, carbon_fraction)
        f_km <- cr_peak_growth_analytic_vec(A, safe_lower_param_vec(k, sk, 1e-8), m, carbon_fraction)
        f_mp <- cr_peak_growth_analytic_vec(A, k, m + sm, carbon_fraction)
        f_mm <- cr_peak_growth_analytic_vec(A, k, safe_lower_param_vec(m, sm, 1.000001), carbon_fraction)
      } else {
        f0   <- cr_interval_growth_vec(A, k, m, t1, t2, carbon_fraction)
        f_Ap <- cr_interval_growth_vec(A + sA, k, m, t1, t2, carbon_fraction)
        f_Am <- cr_interval_growth_vec(safe_lower_param_vec(A, sA, 0), k, m, t1, t2, carbon_fraction)
        f_kp <- cr_interval_growth_vec(A, k + sk, m, t1, t2, carbon_fraction)
        f_km <- cr_interval_growth_vec(A, safe_lower_param_vec(k, sk, 1e-8), m, t1, t2, carbon_fraction)
        f_mp <- cr_interval_growth_vec(A, k, m + sm, t1, t2, carbon_fraction)
        f_mm <- cr_interval_growth_vec(A, k, safe_lower_param_vec(m, sm, 1e-8), t1, t2, carbon_fraction)
      }

      var_A_abs <- ((f_Ap - f_Am) / 2)^2
      var_k_abs <- ((f_kp - f_km) / 2)^2
      var_m_abs <- ((f_mp - f_mm) / 2)^2
      var_E_abs <- var_A_abs + var_k_abs + var_m_abs
      sigma_E_abs <- sqrt(var_E_abs)

      rel_sd_pct <- ifelse(abs(f0) <= min_abs_growth, NA_real_, 100 * sigma_E_abs / abs(f0))
      rel_var_pct2 <- rel_sd_pct^2

      E_A_param_imp <- ifelse(var_E_abs <= 0 | !is.finite(var_E_abs), NA_real_, 100 * var_A_abs / var_E_abs)
      E_k_param_imp <- ifelse(var_E_abs <= 0 | !is.finite(var_E_abs), NA_real_, 100 * var_k_abs / var_E_abs)
      E_m_param_imp <- ifelse(var_E_abs <= 0 | !is.finite(var_E_abs), NA_real_, 100 * var_m_abs / var_E_abs)

      tmp <- accumulate_mean(sum_f0, count_f0, f0, z, max_zone_id); sum_f0 <- tmp$sum; count_f0 <- tmp$count
      tmp <- accumulate_mean(sum_sigma, count_sigma, sigma_E_abs, z, max_zone_id); sum_sigma <- tmp$sum; count_sigma <- tmp$count
      tmp <- accumulate_mean(sum_rel_sd, count_rel_sd, rel_sd_pct, z, max_zone_id); sum_rel_sd <- tmp$sum; count_rel_sd <- tmp$count
      tmp <- accumulate_mean(sum_rel_var, count_rel_var, rel_var_pct2, z, max_zone_id); sum_rel_var <- tmp$sum; count_rel_var <- tmp$count
      tmp <- accumulate_mean(sum_A_imp, count_A_imp, E_A_param_imp, z, max_zone_id); sum_A_imp <- tmp$sum; count_A_imp <- tmp$count
      tmp <- accumulate_mean(sum_k_imp, count_k_imp, E_k_param_imp, z, max_zone_id); sum_k_imp <- tmp$sum; count_k_imp <- tmp$count
      tmp <- accumulate_mean(sum_m_imp, count_m_imp, E_m_param_imp, z, max_zone_id); sum_m_imp <- tmp$sum; count_m_imp <- tmp$count
    }

    rm(vals)
    if (bb %% E_progress_every_blocks == 0 || bb == n_blocks) {
      elapsed <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
      eta <- elapsed / bb * (n_blocks - bb)
      message_time(
        "E block progress | metric=", metric,
        " | ", bb, "/", n_blocks,
        " | elapsed=", round(elapsed, 1), " min",
        " | ETA=", round(eta, 1), " min"
      )
      gc(FALSE)
    }
  }

  out <- strata_lookup %>%
    mutate(
      E_baseline_growth_mean = mean_from_sum_count(sum_f0[strata_id], count_f0[strata_id]),
      E_abs_sigma_mean = mean_from_sum_count(sum_sigma[strata_id], count_sigma[strata_id]),
      E_rel_sd_pct_mean = mean_from_sum_count(sum_rel_sd[strata_id], count_rel_sd[strata_id]),
      E_var_rel_change_pct2 = mean_from_sum_count(sum_rel_var[strata_id], count_rel_var[strata_id]),
      E_A_parameter_importance_pct_mean = mean_from_sum_count(sum_A_imp[strata_id], count_A_imp[strata_id]),
      E_k_parameter_importance_pct_mean = mean_from_sum_count(sum_k_imp[strata_id], count_k_imp[strata_id]),
      E_m_parameter_importance_pct_mean = mean_from_sum_count(sum_m_imp[strata_id], count_m_imp[strata_id]),
      n_valid_pixels = count_rel_var[strata_id],
      source = "E_RF_downscaling",
      source_label = source_nice[["E_RF_downscaling"]],
      metric = metric,
      forest_age_class = metric_info$forest_age_class[match(metric, metric_info$metric)],
      metric_label = metric_info$metric_label[match(metric, metric_info$metric)],
      var_rel_change_pct2 = E_var_rel_change_pct2,
      rel_sd_pct_from_var = sqrt(var_rel_change_pct2),
      rel95_width_pct_from_var = 2 * 1.96 * rel_sd_pct_from_var
    )

  out
}

# Use only metrics available in A-D, plus optional G_peak if present.
metrics_to_process <- metric_info %>%
  filter(metric_col %in% metric_cols_present) %>%
  select(metric, t1, t2) %>%
  distinct()

if (!include_peak_E) {
  metrics_to_process <- metrics_to_process %>% filter(metric != "G_peak")
}

E_summary <- purrr::pmap_dfr(
  list(metrics_to_process$metric, metrics_to_process$t1, metrics_to_process$t2),
  calc_E_for_metric
) %>%
  mutate(
    biome_name = factor(biome_name, levels = selected_biomes),
    continent_name = factor(continent_name, levels = selected_continents),
    source_label = factor(source_label, levels = source_nice)
  )

write_csv(E_summary, file.path(table_dir, "E_RF_downscaling_uncertainty_by_biome_continent_age.csv"))

# -----------------------------
# 7. Combine A-D and E into relative importance and total A-E uncertainty
# -----------------------------

message_time("Combining A-D and E source variances by biome x continent x age metric")

ad_var_for_combine <- ad_summary %>%
  select(source, source_label, biome_name, continent_name, metric, forest_age_class, metric_label,
         n_grid, n_scenario, var_rel_change_pct2, rel_sd_pct_from_var, rel95_width_pct_from_var)

E_var_for_combine <- E_summary %>%
  select(source, source_label, biome_name, continent_name, metric, forest_age_class, metric_label,
         n_valid_pixels, var_rel_change_pct2, rel_sd_pct_from_var, rel95_width_pct_from_var)

source_var_all <- bind_rows(ad_var_for_combine, E_var_for_combine) %>%
  filter(is.finite(var_rel_change_pct2), var_rel_change_pct2 >= 0) %>%
  mutate(
    source_label = recode(source, !!!source_nice),
    source_label = factor(source_label, levels = source_nice),
    biome_name = factor(as.character(biome_name), levels = selected_biomes),
    continent_name = factor(as.character(continent_name), levels = selected_continents)
  )

combined_AE_by_strata <- source_var_all %>%
  group_by(biome_name, continent_name, metric, forest_age_class, metric_label) %>%
  summarise(
    total_var_rel_pct2 = sum(var_rel_change_pct2, na.rm = TRUE),
    n_sources_available = n_distinct(source),
    sources_available = paste(sort(unique(source)), collapse = ";"),
    .groups = "drop"
  ) %>%
  mutate(
    combined_rel_sd_pct = sqrt(total_var_rel_pct2),
    combined_rel95_width_pct = 2 * 1.96 * combined_rel_sd_pct
  )

source_importance_AE <- source_var_all %>%
  left_join(
    combined_AE_by_strata %>%
      select(biome_name, continent_name, metric, total_var_rel_pct2),
    by = c("biome_name", "continent_name", "metric")
  ) %>%
  mutate(
    importance_pct = ifelse(total_var_rel_pct2 > 0, 100 * var_rel_change_pct2 / total_var_rel_pct2, NA_real_)
  )

write_csv(source_var_all, file.path(table_dir, "source_variance_AE_by_biome_continent_age.csv"))
write_csv(combined_AE_by_strata, file.path(table_dir, "combined_AE_uncertainty_by_biome_continent_age.csv"))
write_csv(source_importance_AE, file.path(table_dir, "source_importance_AE_by_biome_continent_age.csv"))

# Compact table for manuscript/SI.
compact_table <- source_importance_AE %>%
  select(biome_name, continent_name, forest_age_class, metric, source, importance_pct) %>%
  pivot_wider(names_from = source, values_from = importance_pct, names_prefix = "importance_") %>%
  left_join(
    combined_AE_by_strata %>%
      select(biome_name, continent_name, forest_age_class, metric, combined_rel_sd_pct, combined_rel95_width_pct, n_sources_available),
    by = c("biome_name", "continent_name", "forest_age_class", "metric")
  ) %>%
  arrange(continent_name, biome_name, metric)

write_csv(compact_table, file.path(table_dir, "compact_AE_uncertainty_table_by_biome_continent_age.csv"))

# -----------------------------
# 8. Figures
# -----------------------------

message_time("Creating figures")

# 8.1 Combined A-E relative 95% width heatmap.
p_combined_heatmap <- combined_AE_by_strata %>%
  mutate(
    biome_name = factor(as.character(biome_name), levels = selected_biomes),
    continent_name = factor(as.character(continent_name), levels = selected_continents),
    metric_label = factor(metric_label, levels = metric_info$metric_label)
  ) %>%
  ggplot(aes(x = continent_name, y = biome_name, fill = combined_rel95_width_pct)) +
  geom_tile(color = "white", linewidth = 0.2) +
  facet_wrap(~ metric_label, ncol = 2) +
  scale_fill_viridis_c(name = "Relative 95%\nwidth (%)", na.value = "gray90") +
  labs(x = NULL, y = NULL, title = "Combined A-E uncertainty by biome, continent, and growth-age metric") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "gray95")
  )

ggsave(file.path(fig_dir, "combined_AE_relative95_width_heatmap_by_biome_continent_age.png"),
       p_combined_heatmap, width = 12, height = 10, dpi = 300)

# 8.2 Relative importance stacked bars, one figure per metric.
for (mm in unique(source_importance_AE$metric)) {
  plot_df <- source_importance_AE %>%
    filter(metric == mm) %>%
    mutate(
      biome_name = factor(as.character(biome_name), levels = selected_biomes),
      continent_name = factor(as.character(continent_name), levels = selected_continents),
      source_label = factor(source_label, levels = source_nice)
    )

  p <- ggplot(plot_df, aes(x = biome_name, y = importance_pct, fill = source_label)) +
    geom_col(width = 0.85) +
    facet_wrap(~ continent_name, ncol = 2) +
    scale_y_continuous(labels = scales::percent_format(scale = 1), limits = c(0, 100)) +
    labs(
      x = NULL,
      y = "Relative importance (%)",
      fill = "Source",
      title = paste0("A-E uncertainty source importance: ", mm)
    ) +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 60, hjust = 1, size = 7),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "gray95"),
      legend.position = "bottom"
    )

  ggsave(file.path(fig_dir, paste0("source_importance_stacked_bar_", sanitize(mm), ".png")),
         p, width = 13, height = 9, dpi = 300)
}

# 8.3 Source-specific importance heatmap, one figure per metric.
for (mm in unique(source_importance_AE$metric)) {
  plot_df <- source_importance_AE %>%
    filter(metric == mm) %>%
    mutate(
      biome_name = factor(as.character(biome_name), levels = selected_biomes),
      continent_name = factor(as.character(continent_name), levels = selected_continents),
      source_label = factor(source_label, levels = source_nice)
    )

  p <- ggplot(plot_df, aes(x = continent_name, y = biome_name, fill = importance_pct)) +
    geom_tile(color = "white", linewidth = 0.2) +
    facet_wrap(~ source_label, ncol = 3) +
    scale_fill_viridis_c(name = "Importance (%)", limits = c(0, 100), na.value = "gray90") +
    labs(
      x = NULL,
      y = NULL,
      title = paste0("Uncertainty source importance by biome and continent: ", mm)
    ) +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "gray95")
    )

  ggsave(file.path(fig_dir, paste0("source_importance_heatmap_", sanitize(mm), ".png")),
         p, width = 12, height = 9, dpi = 300)
}

# 8.4 A-D source-effect distributions by biome/continent/metric.
# This can be large; save one figure per metric.
for (mm in unique(ad_change_long$metric)) {
  plot_df <- ad_change_long %>%
    filter(metric == mm) %>%
    mutate(
      biome_name = factor(as.character(biome_name), levels = selected_biomes),
      continent_name = factor(as.character(continent_name), levels = selected_continents),
      source_label = factor(source_label, levels = source_nice)
    )

  p <- ggplot(plot_df, aes(x = source_label, y = rel_change_pct)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.3) +
    geom_boxplot(outlier.alpha = 0.03, width = 0.65) +
    facet_grid(biome_name ~ continent_name, scales = "free_y") +
    labs(
      x = NULL,
      y = "Relative change from baseline (%)",
      title = paste0("A-D uncertainty effects by biome and continent: ", mm)
    ) +
    theme_bw(base_size = 8) +
    theme(
      axis.text.x = element_text(angle = 60, hjust = 1, size = 6),
      strip.text.y = element_text(size = 6),
      strip.text.x = element_text(size = 7),
      panel.grid.minor = element_blank()
    )

  ggsave(file.path(fig_dir, paste0("AD_relative_change_boxplots_", sanitize(mm), ".png")),
         p, width = 15, height = 14, dpi = 300)
}

# -----------------------------
# 9. Method note
# -----------------------------

method_note <- c(
  "A-E uncertainty summary by biome x continent x growth-age metric",
  "",
  "A-D uncertainty:",
  "  Source-specific relative changes were taken from the v5_fast_serial.R uncertainty runs.",
  "  Each 1-degree grid cell was assigned to a biome and continent using the point-on-surface of the grid cell and the supplied biome/continent shapefiles.",
  "  Source-specific variance was calculated from the distribution of relative changes (%) within each biome x continent x growth-age metric.",
  "",
  "E RF-downscaling uncertainty:",
  "  Mean and 1-sigma rasters for A, k, and m were scaled using the specified scale factors.",
  "  RF parameter uncertainty was propagated to each growth-rate metric using a finite-difference delta method.",
  "  Because only mean and 1-sigma rasters were available, covariance among A, k, and m was not represented.",
  "  E source variance was summarized as the mean pixel-level relative variance within each biome x continent stratum.",
  "",
  "Combined A-E uncertainty:",
  "  A-E source variances were combined at the growth-metric level assuming independence among sources.",
  "  Source importance was calculated as source variance divided by total A-E variance, multiplied by 100.",
  "",
  paste0("carbon_fraction = ", carbon_fraction),
  paste0("min_abs_growth threshold = ", min_abs_growth),
  paste0("include_peak_E = ", include_peak_E)
)
writeLines(method_note, file.path(summary_dir, "README_method_AE_biome_continent_age_uncertainty.txt"))

message_time("Done. Outputs saved to: ", summary_dir)
message_time("Tables saved to: ", table_dir)
message_time("Figures saved to: ", fig_dir)
