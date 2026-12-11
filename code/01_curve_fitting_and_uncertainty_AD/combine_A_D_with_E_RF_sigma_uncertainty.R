# ============================================================
# Combine A-D growth-curve uncertainty with E RF downscaling uncertainty
# using RF mean rasters and 1-sigma parameter uncertainty rasters.
#
# Purpose:
#   (1) Estimate relative importance of uncertainty sources A-E
#   (2) Estimate combined uncertainty from A-E for growth-rate metrics
#
# Inputs:
#   - A-D relative-change CSV files from v5_fast_serial.R
#   - 1-degree grid polygon file with id column
#   - 1-km mean parameter rasters for A, k, m
#   - 1-km 1-sigma uncertainty rasters for A, k, m
#
# Important assumptions:
#   - RF uncertainty rasters are 1-sigma SD of A, k, m across 100 RF runs.
#   - Parameter SD rasters use the same scale factors as the mean rasters.
#   - E uncertainty is propagated with a first-order delta method.
#   - A, k, and m RF errors are treated as independent because covariance
#     among RF parameter predictions is unavailable without the 100 realization stack.
#   - A-D and E are combined by variance addition at the growth-metric level.
# ============================================================

# -----------------------------
# 0. USER SETTINGS
# -----------------------------

# Folder containing v5_fast_serial.R uncertainty outputs
out_dir <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d/results_uncertainty_A_D"

# 1-degree grid used in the CR fitting. Must contain grid_id_col.
# Example: path_grid_1d <- "E:/.../grid_1d.shp"
path_grid_1d <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d/data/1d_grid/grid_world_1.shp"
grid_id_col <- "id"

# Folder containing RF downscaling mean and 1-sigma uncertainty rasters
rf_dir <- file.path(out_dir, "CR_map_uncertainity")

# Mean parameter rasters and scale factors
path_A_mean <- file.path(rf_dir, "a100_combined_to_gcs_treecover2000_v6_cog_crop_agg_1000m.tif")
path_k_mean <- file.path(rf_dir, "k100_combined_to_gcs_treecover2000_v6_cog_crop_agg_1000m.tif")
path_m_mean <- file.path(rf_dir, "m100_combined_to_gcs_treecover2000_v8_cog_crop_agg_1000m.tif")

scale_A <- 0.1
scale_k <- 0.0001
scale_m <- 0.001

# 1-sigma uncertainty rasters and scale factors
path_A_sd <- file.path(rf_dir, "a100_combined_to_gcs_treecover2000_uncertainty_Uint16_v6_cog_agg_1000m.tif")
path_k_sd <- file.path(rf_dir, "k100_combined_to_gcs_treecover2000_uncertainty_Uint16_v6_cog_agg_1000m.tif")
path_m_sd <- file.path(rf_dir, "m100_combined_to_gcs_treecover2000_uncertainty_Uint16_v8_cog_agg_1000m.tif")

# Carbon fraction used in the original growth-rate calculation
carbon_fraction <- 0.5

# Metrics to calculate from CR curves.
# These names must match the relative-change columns from the A-D uncertainty CSVs.
metric_specs <- tibble::tribble(
  ~metric,      ~t1,  ~t2,
  "G_0_20",       0,   20,
  "G_20_100",    20,  100,
  "G_100_200",  100,  200,
  "G_100_300",  100,  300
)

# If TRUE, writes many intermediate source variance rasters.
write_intermediate_source_rasters <- TRUE

# If TRUE, makes quick PNG maps using terra::plot.
make_quick_png_maps <- TRUE

# Optional: cap extreme relative uncertainty values for plotting only.
# The TIFF outputs are not capped unless explicitly noted.
plot_cv_max <- 100
plot_importance_min <- 0
plot_importance_max <- 100

# Output folder
out_E_dir <- file.path(out_dir, "uncertainty_A_E_RF_sigma")
dir.create(out_E_dir, recursive = TRUE, showWarnings = FALSE)

map_dir <- file.path(out_E_dir, "quick_maps")
dir.create(map_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 1. LIBRARIES
# -----------------------------

pkgs <- c("terra", "sf", "dplyr", "tidyr", "readr", "tibble", "stringr")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, FUN.VALUE = logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Install missing packages first: ", paste(missing_pkgs, collapse = ", "), call. = FALSE)
}

library(terra)
library(sf)
library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(stringr)

terraOptions(progress = 1)
terraOptions(tempdir = "E:/zhihua/modis_data/tmp2")

message_time <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
}

check_file <- function(path, label = path) {
  if (!file.exists(path)) {
    stop("Missing required file for ", label, ": ", path, call. = FALSE)
  }
}

safe_read_csv_required <- function(path, label = path) {
  check_file(path, label)
  readr::read_csv(path, show_col_types = FALSE) %>% as_tibble()
}

read_first_existing_csv <- function(out_dir, candidates, label) {
  paths <- file.path(out_dir, candidates)
  idx <- which(file.exists(paths))[1]
  if (is.na(idx)) {
    stop(
      "Could not find ", label, ". Tried:\n",
      paste(paths, collapse = "\n"),
      call. = FALSE
    )
  }
  message_time("Reading ", label, ": ", basename(paths[idx]))
  readr::read_csv(paths[idx], show_col_types = FALSE) %>% as_tibble()
}

write_raster <- function(x, filename, datatype = "FLT4S", overwrite = TRUE) {
  terra::writeRaster(
    x,
    filename = file.path(out_E_dir, filename),
    overwrite = overwrite,
    datatype = datatype,
    gdal = c("COMPRESS=LZW", "TILED=YES", "BIGTIFF=YES")
  )
}

quick_plot <- function(x, filename, main, zlim = NULL) {
  if (!isTRUE(make_quick_png_maps)) return(invisible(NULL))
  png(file.path(map_dir, filename), width = 1800, height = 900, res = 180)
  if (is.null(zlim)) {
    plot(x, main = main)
  } else {
    plot(x, main = main, range = zlim)
  }
  dev.off()
}

# -----------------------------
# 2. LOAD A-D RELATIVE-CHANGE OUTPUTS
# -----------------------------

message_time("Loading A-D relative-change files")

A_change <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "A_AGB_scalar_relative_change_vs_baseline.csv",
    "A_AGB_relative_change_vs_baseline.csv"
  ),
  label = "A AGB relative-change file"
)

B_change <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "B_age_shift_relative_change_vs_baseline.csv",
    "B_disturbance_year_relative_change_vs_baseline.csv"
  ),
  label = "B age-shift relative-change file"
)

C_change <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "C_model_fitting_relative_change_vs_baseline.csv",
    "C_fit_relative_change_vs_baseline.csv"
  ),
  label = "C model-fitting relative-change file"
)

D_change <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "D_field_subsample_relative_change_vs_baseline.csv",
    "D_field_relative_change_vs_baseline.csv"
  ),
  label = "D field-subsample relative-change file"
)

# Only use metrics that exist in all A-D files and are listed in metric_specs.
metric_cols_requested <- paste0("d_", metric_specs$metric, "_pct")
metric_cols_available <- Reduce(
  intersect,
  list(names(A_change), names(B_change), names(C_change), names(D_change), metric_cols_requested)
)

if (length(metric_cols_available) == 0) {
  stop("No common relative-change metric columns found across A-D files.", call. = FALSE)
}

metrics_use <- stringr::str_remove(metric_cols_available, "^d_") %>% stringr::str_remove("_pct$")
metric_specs <- metric_specs %>% filter(metric %in% metrics_use)

message_time("Metrics used: ", paste(metric_specs$metric, collapse = ", "))

# -----------------------------
# 3. ESTIMATE A-D RELATIVE VARIANCE BY 1-DEGREE GRID
# -----------------------------

source_names <- c(
  A = "A_AGB",
  B = "B_age",
  C = "C_model_fitting",
  D = "D_field_bias"
)

estimate_relvar_by_id <- function(df, source_code, source_label) {
  df %>%
    mutate(id = as.character(id)) %>%
    select(id, scenario, uncertainty_source, all_of(metric_cols_available)) %>%
    pivot_longer(
      cols = all_of(metric_cols_available),
      names_to = "metric_col",
      values_to = "rel_change_pct"
    ) %>%
    mutate(
      metric = metric_col %>% stringr::str_remove("^d_") %>% stringr::str_remove("_pct$"),
      rel_change_frac = rel_change_pct / 100
    ) %>%
    group_by(id, metric) %>%
    summarise(
      n = sum(is.finite(rel_change_frac)),
      mean_rel_change_frac = mean(rel_change_frac, na.rm = TRUE),
      rel_var = ifelse(n >= 2, var(rel_change_frac, na.rm = TRUE), NA_real_),
      rel_sd = sqrt(rel_var),
      rel_cv_pct_equiv = 100 * rel_sd,
      .groups = "drop"
    ) %>%
    mutate(
      source_code = source_code,
      source_label = source_label
    )
}

AD_relvar <- bind_rows(
  estimate_relvar_by_id(A_change, "A", source_names[["A"]]),
  estimate_relvar_by_id(B_change, "B", source_names[["B"]]),
  estimate_relvar_by_id(C_change, "C", source_names[["C"]]),
  estimate_relvar_by_id(D_change, "D", source_names[["D"]])
)

readr::write_csv(AD_relvar, file.path(out_E_dir, "AD_relative_variance_by_1d_grid.csv"))

# -----------------------------
# 4. LOAD AND SCALE RF PARAMETER MEAN AND SIGMA RASTERS
# -----------------------------

message_time("Loading RF mean and 1-sigma parameter rasters")

check_file(path_A_mean, "A mean raster")
check_file(path_k_mean, "k mean raster")
check_file(path_m_mean, "m mean raster")
check_file(path_A_sd, "A uncertainty raster")
check_file(path_k_sd, "k uncertainty raster")
check_file(path_m_sd, "m uncertainty raster")

A_mean <- terra::rast(path_A_mean) * scale_A
k_mean <- terra::rast(path_k_mean) * scale_k
m_mean <- terra::rast(path_m_mean) * scale_m

A_sd <- terra::rast(path_A_sd) * scale_A
k_sd <- terra::rast(path_k_sd) * scale_k
m_sd <- terra::rast(path_m_sd) * scale_m

names(A_mean) <- "A_mean"
names(k_mean) <- "k_mean"
names(m_mean) <- "m_mean"
names(A_sd) <- "A_sd"
names(k_sd) <- "k_sd"
names(m_sd) <- "m_sd"

template <- A_mean

align_to_template <- function(x, template, name) {
  if (!terra::compareGeom(x, template, stopOnError = FALSE)) {
    message_time("Resampling ", name, " to A template geometry")
    x <- terra::resample(x, template, method = "bilinear")
  }
  x
}

k_mean <- align_to_template(k_mean, template, "k_mean")
m_mean <- align_to_template(m_mean, template, "m_mean")
A_sd <- align_to_template(A_sd, template, "A_sd")
k_sd <- align_to_template(k_sd, template, "k_sd")
m_sd <- align_to_template(m_sd, template, "m_sd")

# Basic validity mask. Adjust if your accepted parameter range differs.
message_time("Applying basic biological/finite parameter mask")
valid_param <- is.finite(A_mean) & is.finite(k_mean) & is.finite(m_mean) &
  A_mean > 0 & A_mean < 1000 &
  k_mean > 0 & k_mean < 0.5 &
  m_mean > 0 & m_mean < 10 &
  is.finite(A_sd) & is.finite(k_sd) & is.finite(m_sd) &
  A_sd >= 0 & A_sd < 1000 &
  k_sd >= 0 & k_sd < 0.5 &
  m_sd >= 0 & m_sd < 10

A_mean <- terra::ifel(valid_param, A_mean, NA)
k_mean <- terra::ifel(valid_param, k_mean, NA)
m_mean <- terra::ifel(valid_param, m_mean, NA)
A_sd <- terra::ifel(valid_param, A_sd, NA)
k_sd <- terra::ifel(valid_param, k_sd, NA)
m_sd <- terra::ifel(valid_param, m_sd, NA)

template <- A_mean

# -----------------------------
# 5. GROWTH METRIC AND DELTA-METHOD FUNCTIONS
# -----------------------------

# CR stock term: S(t) = (1 - exp(-k*t))^m
S_fun <- function(k, m, t) {
  if (t == 0) {
    return(k * 0)
  }
  base <- 1 - exp(-k * t)
  base^m
}

# dS/dk = m * (1-exp(-k*t))^(m-1) * t*exp(-k*t)
dS_dk_fun <- function(k, m, t) {
  if (t == 0) {
    return(k * 0)
  }
  base <- 1 - exp(-k * t)
  m * base^(m - 1) * t * exp(-k * t)
}

# dS/dm = S(t) * log(1-exp(-k*t))
dS_dm_fun <- function(k, m, t) {
  if (t == 0) {
    return(k * 0)
  }
  base <- 1 - exp(-k * t)
  S <- base^m
  S * log(base)
}

calc_growth_metric <- function(A, k, m, t1, t2, carbon_fraction = 0.47) {
  dt <- t2 - t1
  carbon_fraction * A * (S_fun(k, m, t2) - S_fun(k, m, t1)) / dt
}

calc_E_delta_variance <- function(A, k, m, sd_A, sd_k, sd_m, t1, t2, carbon_fraction = 0.47) {
  dt <- t2 - t1

  S1 <- S_fun(k, m, t1)
  S2 <- S_fun(k, m, t2)

  dS_dk_1 <- dS_dk_fun(k, m, t1)
  dS_dk_2 <- dS_dk_fun(k, m, t2)

  dS_dm_1 <- dS_dm_fun(k, m, t1)
  dS_dm_2 <- dS_dm_fun(k, m, t2)

  # partial derivatives of G = cf * A * (S2-S1) / dt
  dG_dA <- carbon_fraction * (S2 - S1) / dt
  dG_dk <- carbon_fraction * A * (dS_dk_2 - dS_dk_1) / dt
  dG_dm <- carbon_fraction * A * (dS_dm_2 - dS_dm_1) / dt

  var_A_component <- (dG_dA * sd_A)^2
  var_k_component <- (dG_dk * sd_k)^2
  var_m_component <- (dG_dm * sd_m)^2

  var_total <- var_A_component + var_k_component + var_m_component

  c(var_total, var_A_component, var_k_component, var_m_component)
}

# -----------------------------
# 6. RASTERIZE A-D RELATIVE VARIANCE TO 1-KM TEMPLATE
# -----------------------------

message_time("Rasterizing A-D 1-degree relative variances to 1-km template")

check_file(path_grid_1d, "1-degree grid polygon")

grid_1d <- sf::st_read(path_grid_1d, quiet = TRUE)
if (!grid_id_col %in% names(grid_1d)) {
  stop("grid_id_col not found in grid file: ", grid_id_col, call. = FALSE)
}

grid_1d <- grid_1d %>%
  mutate(id = as.character(.data[[grid_id_col]])) %>%
  select(id, geometry)

# Match template CRS.
if (!is.na(terra::crs(template)) && terra::crs(template) != "") {
  grid_1d <- sf::st_transform(grid_1d, terra::crs(template))
}

grid_v <- terra::vect(grid_1d)

rasterize_relvar <- function(source_code, metric) {
  df <- AD_relvar %>%
    filter(source_code == !!source_code, metric == !!metric) %>%
    select(id, rel_var)

  grid_metric <- grid_1d %>%
    left_join(df, by = "id")

  terra::rasterize(terra::vect(grid_metric), template, field = "rel_var", touches = TRUE)
}

# -----------------------------
# 7. COMBINE A-D AND E FOR EACH GROWTH METRIC
# -----------------------------

message_time("Combining A-D and E uncertainties by growth metric")

importance_summary_list <- list()
metric_summary_list <- list()

# Area weights for global summaries. Approximate latitude-area weighting.
y_raster <- terra::init(template, "y")
area_weight <- cos(y_raster * pi / 180)
area_weight <- terra::ifel(is.finite(template), area_weight, NA)

weighted_mean_raster <- function(x, w = area_weight) {
  vals <- terra::global(x * w, "sum", na.rm = TRUE)[1, 1]
  wsum <- terra::global(w * (!is.na(x)), "sum", na.rm = TRUE)[1, 1]
  vals / wsum
}

for (ii in seq_len(nrow(metric_specs))) {

  metric <- metric_specs$metric[ii]
  t1 <- metric_specs$t1[ii]
  t2 <- metric_specs$t2[ii]

  message_time("Processing metric: ", metric, " (", t1, "-", t2, " years)")

  # Baseline growth metric from mean RF parameters
  G_base <- calc_growth_metric(A_mean, k_mean, m_mean, t1, t2, carbon_fraction)
  names(G_base) <- paste0(metric, "_baseline")

  G_base <- terra::ifel(is.finite(G_base) & G_base > 0, G_base, NA)

  # E: RF downscaling uncertainty propagated from A/k/m sigma rasters
  E_stack <- terra::lapp(
    c(A_mean, k_mean, m_mean, A_sd, k_sd, m_sd),
    fun = function(A, k, m, sd_A, sd_k, sd_m) {
      calc_E_delta_variance(A, k, m, sd_A, sd_k, sd_m, t1, t2, carbon_fraction)
    }
  )
  names(E_stack) <- c("E_var_abs", "E_var_A_component", "E_var_k_component", "E_var_m_component")

  E_var_abs <- E_stack[["E_var_abs"]]
  E_var_A <- E_stack[["E_var_A_component"]]
  E_var_k <- E_stack[["E_var_k_component"]]
  E_var_m <- E_stack[["E_var_m_component"]]

  E_rel_var <- E_var_abs / (G_base^2)
  E_rel_var <- terra::ifel(is.finite(E_rel_var) & E_rel_var >= 0, E_rel_var, NA)

  # A-D relative variance rasters from 1-degree uncertainty outputs
  A_rel_var <- rasterize_relvar("A", metric)
  B_rel_var <- rasterize_relvar("B", metric)
  C_rel_var <- rasterize_relvar("C", metric)
  D_rel_var <- rasterize_relvar("D", metric)

  # Ensure no negative or non-finite variances
  A_rel_var <- terra::ifel(is.finite(A_rel_var) & A_rel_var >= 0, A_rel_var, NA)
  B_rel_var <- terra::ifel(is.finite(B_rel_var) & B_rel_var >= 0, B_rel_var, NA)
  C_rel_var <- terra::ifel(is.finite(C_rel_var) & C_rel_var >= 0, C_rel_var, NA)
  D_rel_var <- terra::ifel(is.finite(D_rel_var) & D_rel_var >= 0, D_rel_var, NA)

  # Absolute variances for A-D using pixel-level baseline growth metric
  A_var_abs <- A_rel_var * G_base^2
  B_var_abs <- B_rel_var * G_base^2
  C_var_abs <- C_rel_var * G_base^2
  D_var_abs <- D_rel_var * G_base^2

  total_rel_var <- A_rel_var + B_rel_var + C_rel_var + D_rel_var + E_rel_var
  total_var_abs <- A_var_abs + B_var_abs + C_var_abs + D_var_abs + E_var_abs

  total_rel_sd <- sqrt(total_rel_var)
  total_abs_sd <- sqrt(total_var_abs)

  total_CV_pct <- 100 * total_rel_sd
  rel_CI95_width_pct <- 100 * 2 * 1.96 * total_rel_sd
  lower95 <- G_base - 1.96 * total_abs_sd
  upper95 <- G_base + 1.96 * total_abs_sd

  names(total_CV_pct) <- paste0("AE_total_CV_pct_", metric)
  names(rel_CI95_width_pct) <- paste0("AE_relative_CI95_width_pct_", metric)
  names(total_abs_sd) <- paste0("AE_total_SD_abs_", metric)
  names(lower95) <- paste0("AE_lower95_", metric)
  names(upper95) <- paste0("AE_upper95_", metric)

  # Source importance by variance fraction
  A_imp <- 100 * A_rel_var / total_rel_var
  B_imp <- 100 * B_rel_var / total_rel_var
  C_imp <- 100 * C_rel_var / total_rel_var
  D_imp <- 100 * D_rel_var / total_rel_var
  E_imp <- 100 * E_rel_var / total_rel_var

  names(A_imp) <- paste0("A_importance_pct_", metric)
  names(B_imp) <- paste0("B_importance_pct_", metric)
  names(C_imp) <- paste0("C_importance_pct_", metric)
  names(D_imp) <- paste0("D_importance_pct_", metric)
  names(E_imp) <- paste0("E_importance_pct_", metric)

  # Importance of A/k/m within E only
  E_A_imp <- 100 * E_var_A / E_var_abs
  E_k_imp <- 100 * E_var_k / E_var_abs
  E_m_imp <- 100 * E_var_m / E_var_abs
  names(E_A_imp) <- paste0("E_A_component_importance_pct_", metric)
  names(E_k_imp) <- paste0("E_k_component_importance_pct_", metric)
  names(E_m_imp) <- paste0("E_m_component_importance_pct_", metric)

  # Write outputs
  message_time("Writing rasters for metric: ", metric)

  write_raster(G_base, paste0("baseline_", metric, "_1km.tif"))
  write_raster(total_CV_pct, paste0("AE_total_CV_percent_", metric, "_1km.tif"))
  write_raster(rel_CI95_width_pct, paste0("AE_relative_CI95_width_percent_", metric, "_1km.tif"))
  write_raster(total_abs_sd, paste0("AE_total_SD_abs_", metric, "_1km.tif"))
  write_raster(lower95, paste0("AE_lower95_", metric, "_1km.tif"))
  write_raster(upper95, paste0("AE_upper95_", metric, "_1km.tif"))

  write_raster(A_imp, paste0("A_importance_percent_", metric, "_1km.tif"))
  write_raster(B_imp, paste0("B_importance_percent_", metric, "_1km.tif"))
  write_raster(C_imp, paste0("C_importance_percent_", metric, "_1km.tif"))
  write_raster(D_imp, paste0("D_importance_percent_", metric, "_1km.tif"))
  write_raster(E_imp, paste0("E_importance_percent_", metric, "_1km.tif"))

  write_raster(E_A_imp, paste0("E_A_parameter_importance_percent_", metric, "_1km.tif"))
  write_raster(E_k_imp, paste0("E_k_parameter_importance_percent_", metric, "_1km.tif"))
  write_raster(E_m_imp, paste0("E_m_parameter_importance_percent_", metric, "_1km.tif"))

  if (isTRUE(write_intermediate_source_rasters)) {
    write_raster(A_rel_var, paste0("A_relative_variance_", metric, "_1km.tif"))
    write_raster(B_rel_var, paste0("B_relative_variance_", metric, "_1km.tif"))
    write_raster(C_rel_var, paste0("C_relative_variance_", metric, "_1km.tif"))
    write_raster(D_rel_var, paste0("D_relative_variance_", metric, "_1km.tif"))
    write_raster(E_rel_var, paste0("E_relative_variance_", metric, "_1km.tif"))
    write_raster(E_var_abs, paste0("E_absolute_variance_", metric, "_1km.tif"))
  }

  # Quick maps
  quick_plot(total_CV_pct, paste0("map_AE_total_CV_percent_", metric, ".png"),
             paste0("A-E total CV (%): ", metric), zlim = c(0, plot_cv_max))
  quick_plot(rel_CI95_width_pct, paste0("map_AE_relative_CI95_width_percent_", metric, ".png"),
             paste0("A-E relative 95% interval width (%): ", metric), zlim = c(0, 2 * 1.96 * plot_cv_max))
  quick_plot(E_imp, paste0("map_E_importance_percent_", metric, ".png"),
             paste0("E RF downscaling importance (%): ", metric), zlim = c(plot_importance_min, plot_importance_max))
  quick_plot(A_imp, paste0("map_A_importance_percent_", metric, ".png"),
             paste0("A AGB importance (%): ", metric), zlim = c(plot_importance_min, plot_importance_max))

  # Area-weighted summaries
  imp_df <- tibble(
    metric = metric,
    source = c("A_AGB", "B_age", "C_model_fitting", "D_field_bias", "E_RF_downscaling"),
    area_weighted_importance_pct = c(
      weighted_mean_raster(A_imp),
      weighted_mean_raster(B_imp),
      weighted_mean_raster(C_imp),
      weighted_mean_raster(D_imp),
      weighted_mean_raster(E_imp)
    ),
    area_weighted_relative_variance = c(
      weighted_mean_raster(A_rel_var),
      weighted_mean_raster(B_rel_var),
      weighted_mean_raster(C_rel_var),
      weighted_mean_raster(D_rel_var),
      weighted_mean_raster(E_rel_var)
    )
  )

  E_component_df <- tibble(
    metric = metric,
    component = c("A_parameter", "k_parameter", "m_parameter"),
    area_weighted_importance_within_E_pct = c(
      weighted_mean_raster(E_A_imp),
      weighted_mean_raster(E_k_imp),
      weighted_mean_raster(E_m_imp)
    )
  )

  metric_df <- tibble(
    metric = metric,
    baseline_area_weighted_mean = weighted_mean_raster(G_base),
    total_CV_pct_area_weighted_mean = weighted_mean_raster(total_CV_pct),
    relative_CI95_width_pct_area_weighted_mean = weighted_mean_raster(rel_CI95_width_pct),
    total_SD_abs_area_weighted_mean = weighted_mean_raster(total_abs_sd)
  )

  importance_summary_list[[metric]] <- imp_df
  metric_summary_list[[paste0(metric, "_metric")]] <- metric_df
  metric_summary_list[[paste0(metric, "_E_components")]] <- E_component_df
}

importance_summary <- bind_rows(importance_summary_list)
metric_summary <- bind_rows(metric_summary_list)

readr::write_csv(importance_summary, file.path(out_E_dir, "AE_area_weighted_relative_importance_by_metric.csv"))
readr::write_csv(metric_summary, file.path(out_E_dir, "AE_area_weighted_metric_summary.csv"))

# -----------------------------
# 8. WRITE METHOD NOTE
# -----------------------------

method_note <- c(
  "A-E uncertainty combination method",
  "",
  "A-D uncertainty was estimated from the relative-change distributions generated by the 1-degree uncertainty analysis.",
  "For each 1-degree grid cell, source-specific relative variance was calculated for each growth metric.",
  "These 1-degree relative-variance estimates were rasterized to the 1-km RF template.",
  "",
  "E uncertainty was estimated from 1-km RF mean parameter rasters and 1-sigma parameter uncertainty rasters for A, k, and m.",
  "Because the 100 RF realization stacks were not available, uncertainty in E was propagated using a first-order delta method.",
  "The method treats A, k, and m RF errors as independent and therefore does not include covariance among parameters.",
  "If the RF realization stacks become available, a full Monte Carlo propagation should replace this approximation.",
  "",
  "For each metric, total A-E variance was calculated as Var_A + Var_B + Var_C + Var_D + Var_E.",
  "Relative importance was calculated as 100 * Var_source / Var_total.",
  "Combined uncertainty outputs include total CV, relative 95% interval width, absolute SD, and lower/upper 95% bounds."
)

writeLines(method_note, con = file.path(out_E_dir, "README_method_AE_uncertainty_combination.txt"))

message_time("A-E uncertainty combination complete. Outputs saved to: ", out_E_dir)


