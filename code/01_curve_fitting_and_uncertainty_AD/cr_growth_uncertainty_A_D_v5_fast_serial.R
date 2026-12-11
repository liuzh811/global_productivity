# ============================================================
# Chapman-Richards 1-degree growth curve fitting + uncertainty A-D
#
# Purpose:
#   1) Replicate the original 1-degree CR curve fitting workflow.
#   2) Quantify uncertainty from:
#      A. AGB uncertainty
#      B. disturbance-year / forest-age uncertainty
#      C. CR model-fitting uncertainty
#      D. field-data geographic / age-class sampling bias
#      plus an optional combined A-D Monte Carlo experiment.
#
# Original fitting logic preserved:
#   - RS young-forest data: bbox +/- 0.5 degrees
#   - Old-forest AGB data for A_value: bbox +/- 0.5 degrees
#   - Field data: bbox +/- 1 degree, i.e. 3 x 3 degree window
#   - Age bins: 3-year intervals from 1 to 300 years
#   - Outlier removal: 1.5 x IQR within each age bin
#   - A_value fixed as 95th percentile of old-forest biomass
#   - Fit only k and m using minpack.lm::nlsLM
#   - Fit data limited to Age_mid <= 150
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE)
# Future parallel workers must export large RS/old-forest tables.
# Keep this high enough only if you intentionally enable future parallelization.
options(future.globals.maxSize = 50 * 1024^3)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(sf)
  library(minpack.lm)
  library(future.apply)
  library(purrr)
  library(data.table)
})

# ============================================================
# 0. USER SETTINGS
# ============================================================

# ---- Paths ----
# Edit these paths to match your machine.
base_dir <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d"
out_dir  <- file.path(base_dir, "results_uncertainty_A_D")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

path_grid  <- file.path(base_dir, "data/1d_grid/grid_world_1.shp")
path_rs    <- file.path(base_dir, "data/rs_data_35_with_location.csv")
path_old   <- file.path(base_dir, "data/old_forest_all_new_with_location.csv")
path_field <- file.path(base_dir, "data/combined_field_data.csv")

# Optional: bad IDs manually removed in your original workflow.
path_bad_ids <- file.path(base_dir, "results_20240520_withSavanah/bad_ids.csv")

# Optional Savannah additions. Set use_savannah = FALSE if already merged or not needed.
use_savannah <- TRUE
path_rs_sav  <- file.path(base_dir, "results_20240520_withSavanah/data_0524_savana_sample/rs_data_35_with_location_savannal.csv")
path_old_sav <- file.path(base_dir, "results_20240520_withSavanah/data_0524_savana_sample/old_forest_all_new_with_location_savannal2.csv")

# Alternative AGB products for A2 product-comparison uncertainty.
# Leave empty if not ready. Each item should contain rs_path and old_path.
# Example:
# alternative_agb_products <- list(
#   ESA_CCI = list(rs_path = "E:/.../rs_data_35_esa.csv",
#                  old_path = "E:/.../old_forest_esa.csv"),
#   Yan_new = list(rs_path = "E:/.../rs_data_35_yan.csv",
#                  old_path = "E:/.../old_forest_yan.csv")
# )
alternative_agb_products <- list()

# ---- Computation ----
n_workers <- 1                 # safest default. Use >1 only if you have enough RAM.
allow_future_parallel <- FALSE  # set TRUE only after the baseline works; Windows copies large data to workers.
future_globals_max_gb <- 50     # used only when allow_future_parallel = TRUE
seed_global <- 20260520

# Number of repeats. Increase after testing.
n_boot_fit      <- 20         # C. fitting bootstrap
n_boot_field    <- 20         # D. field-data subsampling
n_combined_mc   <- 50         # combined A-D Monte Carlo

# Use smaller values for a quick test.
quick_test <- FALSE
quick_test_n_ids <- 50

# ---- Progress reporting ----
# In serial mode, print status every N grid cells and at every percent step.
# Lower progress_every_n if you want more frequent messages.
print_progress <- TRUE
progress_every_n <- 100
progress_every_pct <- 5

# Fast serial mode: avoid scanning multi-GB tables for every grid cell.
# This keeps n_workers = 1 but uses data.table + 1-degree spatial bins.
use_fast_datatable <- TRUE

# ---- Model settings ----
carbon_fraction <- 0.47
max_age <- 300
fit_age_max <- 150
age_bin_width <- 3
A_quantile <- 0.95

# Original validity filtering.
valid_R2_min <- 0.5
valid_k_min <- 0        # set to -Inf to reproduce your old code exactly
valid_k_max <- 0.5
valid_m_min <- 0
valid_m_max <- 10

# Field-data bias stratification.
# The code will use whichever of these columns exist in field_data.
# If none exist, it stratifies by age_class only.
field_candidate_strata_cols <- c(
  "continent", "Continent", "CONTINENT",
  "biome", "Biome", "BIOME",
  "gez_name", "GEZ_NAME",
  "eco_name", "ECO_NAME",
  "region", "Region", "REGION"
)

# ============================================================
# 1. HELPER FUNCTIONS
# ============================================================

message_time <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
}

format_elapsed <- function(seconds) {
  if (!is.finite(seconds) || is.na(seconds)) return("NA")
  seconds <- as.numeric(seconds)
  if (seconds < 60) return(sprintf("%.1f sec", seconds))
  if (seconds < 3600) return(sprintf("%.1f min", seconds / 60))
  sprintf("%.2f hr", seconds / 3600)
}

should_print_progress <- function(ii, n, every_n = 100, every_pct = 5) {
  if (n <= 0) return(FALSE)
  if (ii == 1 || ii == n) return(TRUE)
  if (!is.null(every_n) && every_n > 0 && ii %% every_n == 0) return(TRUE)
  if (!is.null(every_pct) && every_pct > 0) {
    prev_pct_bucket <- floor(((ii - 1) / n) * 100 / every_pct)
    curr_pct_bucket <- floor((ii / n) * 100 / every_pct)
    return(curr_pct_bucket > prev_pct_bucket)
  }
  FALSE
}

print_run_progress <- function(ii, n, param_i, scenario, uncertainty_source, start_time) {
  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  rate <- ifelse(ii > 0, elapsed / ii, NA_real_)
  remaining <- rate * (n - ii)

  status_i <- tryCatch(param_i$status[1], error = function(e) NA_character_)
  reason_i <- tryCatch(param_i$fail_reason[1], error = function(e) NA_character_)

  extra <- ""
  if (!is.na(status_i) && identical(status_i, "failed") && !is.na(reason_i)) {
    extra <- paste0(" | last fail: ", substr(reason_i, 1, 120))
  }

  message_time(
    "Progress | source=", uncertainty_source,
    " | scenario=", scenario,
    " | ", ii, "/", n,
    " (", sprintf("%.1f", 100 * ii / n), "%)",
    " | elapsed=", format_elapsed(elapsed),
    " | ETA=", format_elapsed(remaining),
    extra
  )
}

bootstrap_rows <- function(df) {
  if (is.null(df) || nrow(df) == 0) return(df)
  df[sample.int(nrow(df), size = nrow(df), replace = TRUE), , drop = FALSE]
}

safe_read_csv <- function(path) {
  if (!file.exists(path)) stop("File does not exist: ", path)
  read.csv(path, stringsAsFactors = FALSE)
}

# Robust row-bind for optional Savannah files or alternative product files.
# This avoids failures when exported row-index columns such as X differ in type
# across CSVs, e.g., integer in one file and character in another.
drop_export_index_cols <- function(df) {
  index_cols <- c("X", "X.1", "X.2", "...1", "row", "rowid", "index")
  df %>% select(-any_of(index_cols))
}

bind_common_rows_safely <- function(df1, df2, drop_index_cols = TRUE) {
  if (drop_index_cols) {
    df1 <- drop_export_index_cols(df1)
    df2 <- drop_export_index_cols(df2)
  }

  common_cols <- intersect(names(df1), names(df2))
  if (length(common_cols) == 0) {
    stop("No common columns found for binding.")
  }

  df1 <- df1 %>% select(all_of(common_cols))
  df2 <- df2 %>% select(all_of(common_cols))

  # If any common column has incompatible storage modes, coerce both to character.
  # Later, standardize_input_tables() converts required numeric columns back to numeric.
  for (cc in common_cols) {
    class1 <- class(df1[[cc]])[1]
    class2 <- class(df2[[cc]])[1]
    if (!identical(class1, class2)) {
      df1[[cc]] <- as.character(df1[[cc]])
      df2[[cc]] <- as.character(df2[[cc]])
    }
  }

  bind_rows(df1, df2)
}

standardize_input_tables <- function(rs_data_35, old_forest_all, field_data, grid.1d) {
  # Make IDs character.
  if ("id" %in% names(rs_data_35)) rs_data_35$id <- as.character(rs_data_35$id)
  if ("id" %in% names(field_data)) field_data$id <- as.character(field_data$id)
  if ("id" %in% names(grid.1d)) grid.1d$id <- as.character(grid.1d$id)

  # Required column checks.
  req_rs <- c("age", "biomass", "longitude", "latitude")
  req_old <- c("biomass", "longitude", "latitude")
  req_field <- c("age", "biomass", "lon", "lat")
  req_grid <- c("id")

  miss_rs <- setdiff(req_rs, names(rs_data_35))
  miss_old <- setdiff(req_old, names(old_forest_all))
  miss_field <- setdiff(req_field, names(field_data))
  miss_grid <- setdiff(req_grid, names(grid.1d))

  if (length(miss_rs) > 0) stop("rs_data_35 missing columns: ", paste(miss_rs, collapse = ", "))
  if (length(miss_old) > 0) stop("old_forest_all missing columns: ", paste(miss_old, collapse = ", "))
  if (length(miss_field) > 0) stop("field_data missing columns: ", paste(miss_field, collapse = ", "))
  if (length(miss_grid) > 0) stop("grid.1d missing columns: ", paste(miss_grid, collapse = ", "))

  # Numeric conversions.
  rs_data_35 <- rs_data_35 %>%
    mutate(
      age = as.numeric(age),
      biomass = as.numeric(biomass),
      longitude = as.numeric(longitude),
      latitude = as.numeric(latitude)
    )

  old_forest_all <- old_forest_all %>%
    mutate(
      biomass = as.numeric(biomass),
      longitude = as.numeric(longitude),
      latitude = as.numeric(latitude)
    )

  field_data <- field_data %>%
    mutate(
      age = as.numeric(age),
      biomass = as.numeric(biomass),
      lon = as.numeric(lon),
      lat = as.numeric(lat)
    )

  list(
    rs_data_35 = rs_data_35,
    old_forest_all = old_forest_all,
    field_data = field_data,
    grid.1d = grid.1d
  )
}

cr_agb <- function(age, A, k, m) {
  A * (1 - exp(-k * age))^m
}

calc_growth_metrics <- function(A, k, m, carbon_fraction = 0.47, max_age = 300) {
  age_seq <- 0:max_age
  agb <- suppressWarnings(cr_agb(age_seq, A, k, m))
  agc <- carbon_fraction * agb
  annual_growth <- diff(agc) # growth from t to t+1; length max_age

  idx <- function(age) age + 1

  tibble(
    AGC_20 = agc[idx(20)],
    AGC_100 = agc[idx(100)],
    AGC_200 = agc[idx(200)],
    AGC_300 = agc[idx(300)],
    G_0_20 = (agc[idx(20)] - agc[idx(0)]) / 20,
    G_20_100 = (agc[idx(100)] - agc[idx(20)]) / 80,
    G_100_200 = (agc[idx(200)] - agc[idx(100)]) / 100,
    G_100_300 = (agc[idx(300)] - agc[idx(100)]) / 200,
    G_peak = max(annual_growth, na.rm = TRUE),
    Age_peak = which.max(annual_growth) - 1
  )
}

make_age_class <- function(age) {
  case_when(
    age <= 20 ~ "0_20",
    age <= 100 ~ "20_100",
    TRUE ~ "100_plus"
  )
}

sample_by_strata <- function(df, frac, strata_cols, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (nrow(df) == 0 || frac >= 1) return(df)

  strata_cols <- intersect(strata_cols, names(df))
  if (length(strata_cols) == 0) strata_cols <- "age_class"

  df %>%
    group_by(across(all_of(strata_cols))) %>%
    group_modify(~ {
      n_take <- max(1, floor(nrow(.x) * frac))
      dplyr::slice_sample(.x, n = n_take, replace = FALSE)
    }) %>%
    ungroup()
}


# ------------------------------------------------------------
# Fast serial helpers
# ------------------------------------------------------------
# The original dplyr filters scan the full RS/old/field tables for every 1-degree grid.
# With millions of rows and thousands of grids, that is the dominant bottleneck.
# These helpers convert inputs to keyed data.table objects with coarse 1-degree bins.
# Each grid then queries only nearby lon/lat bins before applying the exact bbox filter.

make_grid_bbox_table <- function(grid.1d) {
  if (all(c("id", "xmin", "xmax", "ymin", "ymax") %in% names(grid.1d))) {
    out <- as.data.table(grid.1d[, c("id", "xmin", "xmax", "ymin", "ymax")])
    out[, id := as.character(id)]
    setkey(out, id)
    return(out)
  }

  geom <- sf::st_geometry(grid.1d)
  bbox_mat <- do.call(rbind, lapply(seq_along(geom), function(i) as.numeric(sf::st_bbox(geom[[i]]))))
  colnames(bbox_mat) <- c("xmin", "ymin", "xmax", "ymax")

  out <- data.table(
    id = as.character(grid.1d$id),
    xmin = bbox_mat[, "xmin"],
    ymin = bbox_mat[, "ymin"],
    xmax = bbox_mat[, "xmax"],
    ymax = bbox_mat[, "ymax"]
  )
  setkey(out, id)
  out
}

make_point_dt <- function(df, lon_col, lat_col, keep_cols = NULL) {
  keep_cols <- unique(c(keep_cols, lon_col, lat_col))
  keep_cols <- intersect(keep_cols, names(df))
  dt <- as.data.table(df[, keep_cols, drop = FALSE])

  dt[, (lon_col) := as.numeric(get(lon_col))]
  dt[, (lat_col) := as.numeric(get(lat_col))]
  dt <- dt[is.finite(get(lon_col)) & is.finite(get(lat_col))]

  dt[, lon_bin := floor(get(lon_col))]
  dt[, lat_bin := floor(get(lat_col))]
  setkey(dt, lon_bin, lat_bin)
  dt
}

subset_window_dt <- function(dt, lon_col, lat_col, xmin, xmax, ymin, ymax) {
  if (!data.table::is.data.table(dt) || !("lon_bin" %in% names(dt)) || !("lat_bin" %in% names(dt))) {
    stop("subset_window_dt expects a data.table with lon_bin and lat_bin columns.")
  }

  lon_bins <- seq(floor(xmin), floor(xmax), by = 1)
  lat_bins <- seq(floor(ymin), floor(ymax), by = 1)

  # Query only coarse candidate bins, then apply the exact numeric bounding box.
  cand <- dt[CJ(lon_bin = lon_bins, lat_bin = lat_bins), nomatch = 0, allow.cartesian = TRUE]
  cand[get(lon_col) >= xmin & get(lon_col) <= xmax & get(lat_col) >= ymin & get(lat_col) <= ymax]
}

prepare_fast_tables <- function(grid.1d, rs_data_35, old_forest_all, field_data, field_strata_cols = character(0)) {
  message_time("Preparing fast data.table spatial indexes")
  t0 <- Sys.time()

  grid_bbox <- make_grid_bbox_table(grid.1d)

  rs_dt <- make_point_dt(
    rs_data_35,
    lon_col = "longitude",
    lat_col = "latitude",
    keep_cols = c("age", "biomass", "longitude", "latitude")
  )

  old_dt <- make_point_dt(
    old_forest_all,
    lon_col = "longitude",
    lat_col = "latitude",
    keep_cols = c("biomass", "longitude", "latitude")
  )

  field_keep <- unique(c("age", "biomass", "lon", "lat", field_strata_cols))
  field_dt <- make_point_dt(
    field_data,
    lon_col = "lon",
    lat_col = "lat",
    keep_cols = field_keep
  )

  message_time(
    "Fast indexes ready | rs rows=", nrow(rs_dt),
    " | old rows=", nrow(old_dt),
    " | field rows=", nrow(field_dt),
    " | elapsed=", format_elapsed(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  )

  list(grid_bbox = grid_bbox, rs_dt = rs_dt, old_dt = old_dt, field_dt = field_dt)
}

prepare_age_bin_summary <- function(data_eco, age_bin_width = 3, max_age = 300) {
  # Replicates original: breaks = seq(1, 300, by = 3), right = FALSE.
  # Ages outside these intervals become NA and are removed.
  data_eco %>%
    mutate(
      age = as.numeric(age),
      biomass = as.numeric(biomass)
    ) %>%
    filter(is.finite(age), is.finite(biomass), biomass > 0) %>%
    mutate(
      Age_interval = cut(
        age,
        breaks = seq(1, max_age, by = age_bin_width),
        include.lowest = TRUE,
        right = FALSE
      ),
      Age_mid = age_bin_width * (as.numeric(as.factor(Age_interval)) - 1) + 2
    ) %>%
    filter(!is.na(Age_interval), !is.na(Age_mid)) %>%
    group_by(Age_mid) %>%
    filter(
      biomass > quantile(biomass, 0.25, na.rm = TRUE) - 1.5 * IQR(biomass, na.rm = TRUE),
      biomass < quantile(biomass, 0.75, na.rm = TRUE) + 1.5 * IQR(biomass, na.rm = TRUE)
    ) %>%
    ungroup() %>%
    group_by(Age_interval, Age_mid) %>%
    summarise(
      Median_agb = median(biomass, na.rm = TRUE),
      Mean_agb = mean(biomass, na.rm = TRUE),
      n = dplyr::n(),
      .groups = "drop"
    )
}

# bootstrap_age_bins <- function(age_bin_summary, seed = NULL) {
  # if (!is.null(seed)) set.seed(seed)
  # if (nrow(age_bin_summary) == 0) return(age_bin_summary)
  # age_bin_summary %>% slice_sample(n = n(), replace = TRUE)
  
# }

bootstrap_age_bins <- function(age_bin_summary, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  bootstrap_rows(age_bin_summary)
}

make_fail_param <- function(id, scenario, uncertainty_source, fail_reason) {
  tibble(
    id = as.character(id),
    scenario = scenario,
    uncertainty_source = uncertainty_source,
    status = "failed",
    fail_reason = fail_reason,
    fit_A = NA_real_,
    fit_k = NA_real_,
    fit_m = NA_real_,
    R_square = NA_real_,
    n_rs = NA_integer_,
    n_field = NA_integer_,
    n_old = NA_integer_,
    n_age_bins = NA_integer_,
    AGC_20 = NA_real_, AGC_100 = NA_real_, AGC_200 = NA_real_, AGC_300 = NA_real_,
    G_0_20 = NA_real_, G_20_100 = NA_real_, G_100_200 = NA_real_, G_100_300 = NA_real_,
    G_peak = NA_real_, Age_peak = NA_real_
  )
}

fit_cr_one_grid <- function(
  eco_name,
  grid.1d,
  rs_data_35,
  field_data,
  old_forest_all,
  scenario = "baseline",
  uncertainty_source = "baseline",
  agb_factor_rs = 1,
  agb_factor_old = 1,
  age_shift_rs = 0,
  field_sample_frac = 1,
  field_strata_cols = character(0),
  do_bootstrap_age_bins = FALSE,
  do_bootstrap_old_forest = FALSE,
  seed = NULL,
  return_diagnostics = FALSE,
  carbon_fraction = 0.47,
  max_age = 300,
  fit_age_max = 150,
  age_bin_width = 3,
  A_quantile = 0.95
) {

  if (!is.null(seed)) set.seed(seed)
  eco_name <- as.character(eco_name)

  # Fast path: grid.1d is already a bbox data.table.
  # Fallback path: grid.1d is the original sf object.
  if (data.table::is.data.table(grid.1d) && all(c("id", "xmin", "xmax", "ymin", "ymax") %in% names(grid.1d))) {
    g1 <- grid.1d[.(eco_name)]
    if (nrow(g1) == 0) {
      return(list(
        param = make_fail_param(eco_name, scenario, uncertainty_source, "grid_id_not_found"),
        age_bins = tibble(),
        growth_curve = tibble()
      ))
    }
    bbox_xmin <- g1$xmin[1]
    bbox_xmax <- g1$xmax[1]
    bbox_ymin <- g1$ymin[1]
    bbox_ymax <- g1$ymax[1]
  } else {
    g1 <- grid.1d %>% filter(id == eco_name)
    if (nrow(g1) == 0) {
      return(list(
        param = make_fail_param(eco_name, scenario, uncertainty_source, "grid_id_not_found"),
        age_bins = tibble(),
        growth_curve = tibble()
      ))
    }
    bbox <- sf::st_bbox(g1)
    bbox_xmin <- bbox$xmin
    bbox_xmax <- bbox$xmax
    bbox_ymin <- bbox$ymin
    bbox_ymax <- bbox$ymax
  }

  # Original windows.
  xmin  <- bbox_xmin - 1
  xmax  <- bbox_xmax + 1
  ymin  <- bbox_ymin - 1
  ymax  <- bbox_ymax + 1

  xmin1 <- bbox_xmin - 0.5
  xmax1 <- bbox_xmax + 0.5
  ymin1 <- bbox_ymin - 0.5
  ymax1 <- bbox_ymax + 0.5

  # Old forest for A_value.
  if (data.table::is.data.table(old_forest_all) && all(c("lon_bin", "lat_bin") %in% names(old_forest_all))) {
    data_eco_old <- subset_window_dt(old_forest_all, "longitude", "latitude", xmin1, xmax1, ymin1, ymax1)[
      , .(biomass = as.numeric(biomass) * agb_factor_old)
    ][is.finite(biomass) & biomass > 0]
    data_eco_old <- as_tibble(data_eco_old)
  } else {
    data_eco_old <- old_forest_all %>%
      filter(
        longitude >= xmin1, longitude <= xmax1,
        latitude >= ymin1, latitude <= ymax1
      ) %>%
      mutate(biomass = biomass * agb_factor_old) %>%
      filter(is.finite(biomass), biomass > 0)
  }

  if (do_bootstrap_old_forest && nrow(data_eco_old) > 0) {
    # data_eco_old <- data_eco_old %>% slice_sample(n = n(), replace = TRUE)
	data_eco_old <- bootstrap_rows(data_eco_old)
  }

  # RS young forest data.
  if (data.table::is.data.table(rs_data_35) && all(c("lon_bin", "lat_bin") %in% names(rs_data_35))) {
    rs_select <- subset_window_dt(rs_data_35, "longitude", "latitude", xmin1, xmax1, ymin1, ymax1)[
      , .(
        age = pmax(1, as.numeric(age) + age_shift_rs),
        biomass = as.numeric(biomass) * agb_factor_rs,
        source = "RS"
      )
    ][is.finite(age) & is.finite(biomass) & biomass > 0]
    rs_select <- as_tibble(rs_select)
  } else {
    rs_select <- rs_data_35 %>%
      filter(
        longitude >= xmin1, longitude <= xmax1,
        latitude >= ymin1, latitude <= ymax1
      ) %>%
      transmute(
        age = pmax(1, age + age_shift_rs),
        biomass = biomass * agb_factor_rs,
        source = "RS"
      ) %>%
      filter(is.finite(age), is.finite(biomass), biomass > 0)
  }

  # Field data from 3 x 3 degree window.
  # Keep optional strata columns if present.
  existing_strata <- intersect(field_strata_cols, names(field_data))

  if (data.table::is.data.table(field_data) && all(c("lon_bin", "lat_bin") %in% names(field_data))) {
    field_select <- subset_window_dt(field_data, "lon", "lat", xmin, xmax, ymin, ymax)
    field_select <- as_tibble(field_select) %>% mutate(age_class = make_age_class(age))
  } else {
    field_select <- field_data %>%
      filter(
        lon >= xmin, lon <= xmax,
        lat >= ymin, lat <= ymax
      ) %>%
      mutate(age_class = make_age_class(age))
  }

  if (length(existing_strata) > 0) {
    field_select <- field_select %>%
      select(age, biomass, age_class, all_of(existing_strata))
  } else {
    field_select <- field_select %>%
      select(age, biomass, age_class)
  }

  if (field_sample_frac < 1) {
    field_select <- sample_by_strata(
      df = field_select,
      frac = field_sample_frac,
      strata_cols = c(existing_strata, "age_class"),
      seed = seed
    )
  }

  field_select <- field_select %>%
    transmute(
      age = age,
      biomass = biomass,
      source = "Field"
    ) %>%
    filter(is.finite(age), is.finite(biomass), biomass > 0)

  data_eco <- bind_rows(
    rs_select %>% select(age, biomass, source),
    field_select %>% select(age, biomass, source)
  )

  if (nrow(data_eco_old) <= 10) {
    return(list(
      param = make_fail_param(eco_name, scenario, uncertainty_source, "too_few_old_forest_points"),
      age_bins = tibble(),
      growth_curve = tibble()
    ))
  }

  age_bin_summary <- prepare_age_bin_summary(
    data_eco = data_eco,
    age_bin_width = age_bin_width,
    max_age = max_age
  )

  if (return_diagnostics && nrow(age_bin_summary) > 0) {
    age_bin_summary <- age_bin_summary %>% mutate(id = eco_name)
  }

  if (nrow(age_bin_summary) <= 4) {
    return(list(
      param = make_fail_param(eco_name, scenario, uncertainty_source, "too_few_age_bins_after_filtering"),
      age_bins = if (return_diagnostics) age_bin_summary else tibble(),
      growth_curve = tibble()
    ))
  }

  data_fit <- age_bin_summary %>% filter(Age_mid <= fit_age_max)

  if (nrow(data_fit) <= 4) {
    return(list(
      param = make_fail_param(eco_name, scenario, uncertainty_source, "too_few_fit_age_bins_le_fit_age_max"),
      age_bins = if (return_diagnostics) age_bin_summary else tibble(),
      growth_curve = tibble()
    ))
  }

  if (do_bootstrap_age_bins) {
    data_fit <- bootstrap_age_bins(data_fit, seed = seed)
  }

  A_value <- as.numeric(quantile(data_eco_old$biomass, probs = A_quantile, na.rm = TRUE))

  if (!is.finite(A_value) || A_value <= 0) {
    return(list(
      param = make_fail_param(eco_name, scenario, uncertainty_source, "invalid_A_value"),
      age_bins = if (return_diagnostics) age_bin_summary else tibble(),
      growth_curve = tibble()
    ))
  }

  F <- function(m, k, t) {
    A_value * (1 - exp(-k * t))^m
  }

  # Original initialization, with safe fallback.
  k_init <- suppressWarnings(
    max(data_fit$Age_mid, na.rm = TRUE) /
      ((max(data_fit$Median_agb, na.rm = TRUE) - min(data_fit$Median_agb, na.rm = TRUE)) /
         (max(data_fit$Age_mid, na.rm = TRUE) - min(data_fit$Age_mid, na.rm = TRUE)))
  )

  if (!is.finite(k_init) || k_init <= 0 || k_init > 1) {
    k_init <- 0.03
  }

  p0_list <- list(
    list(m = 3, k = k_init),
    list(m = 3, k = 0.03)
  )

  model <- NULL
  fit_error <- NULL

  for (p0 in p0_list) {
    model_try <- try(
      nlsLM(
        Median_agb ~ F(m, k, Age_mid),
        data = data_fit,
        start = p0,
        control = nls.lm.control(maxiter = 1024)
      ),
      silent = TRUE
    )

    if (!inherits(model_try, "try-error")) {
      model <- model_try
      break
    } else {
      fit_error <- as.character(model_try)
    }
  }

  if (is.null(model)) {
    return(list(
      param = make_fail_param(eco_name, scenario, uncertainty_source, paste0("nlsLM_failed: ", fit_error)),
      age_bins = if (return_diagnostics) age_bin_summary else tibble(),
      growth_curve = tibble()
    ))
  }

  k_value <- as.numeric(coef(model)["k"])
  m_value <- as.numeric(coef(model)["m"])

  RSS <- sum(residuals(model)^2, na.rm = TRUE)
  TSS <- sum((data_fit$Median_agb - mean(data_fit$Median_agb, na.rm = TRUE))^2, na.rm = TRUE)
  R_square <- 1 - (RSS / TSS)

  metrics <- calc_growth_metrics(
    A = A_value,
    k = k_value,
    m = m_value,
    carbon_fraction = carbon_fraction,
    max_age = max_age
  )

  param <- tibble(
    id = eco_name,
    scenario = scenario,
    uncertainty_source = uncertainty_source,
    status = "success",
    fail_reason = NA_character_,
    fit_A = A_value,
    fit_k = k_value,
    fit_m = m_value,
    R_square = R_square,
    n_rs = nrow(rs_select),
    n_field = nrow(field_select),
    n_old = nrow(data_eco_old),
    n_age_bins = nrow(data_fit)
  ) %>%
    bind_cols(metrics)

  growth_curve <- tibble()

  if (return_diagnostics) {
    age_seq <- seq(1, max_age, by = 1)
    growth_values <- cr_agb(age_seq, A_value, k_value, m_value)

    growth_curve <- tibble(
      id = eco_name,
      Age = age_seq,
      Growth = growth_values,
      Type = "Growth Function"
    ) %>%
      bind_rows(
        tibble(
          id = eco_name,
          Age = max_age,
          Growth = A_value,
          Type = "A Value"
        )
      )
  }

  list(
    param = param,
    age_bins = if (return_diagnostics) age_bin_summary else tibble(),
    growth_curve = growth_curve
  )
}

run_fit_for_ids <- function(
  ids,
  grid.1d,
  rs_data_35,
  field_data,
  old_forest_all,
  scenario = "baseline",
  uncertainty_source = "baseline",
  agb_factor_rs = 1,
  agb_factor_old = 1,
  age_shift_rs = 0,
  field_sample_frac = 1,
  field_strata_cols = character(0),
  do_bootstrap_age_bins = FALSE,
  do_bootstrap_old_forest = FALSE,
  seed_base = 1,
  return_diagnostics = FALSE,
  carbon_fraction = 0.47,
  max_age = 300,
  fit_age_max = 150,
  age_bin_width = 3,
  A_quantile = 0.95,
  use_parallel = allow_future_parallel,
  print_progress_local = print_progress,
  progress_every_n_local = progress_every_n,
  progress_every_pct_local = progress_every_pct
) {

  n_ids <- length(ids)
  start_time <- Sys.time()
  message_time("Running scenario: ", scenario, " | source: ", uncertainty_source, " | n_ids = ", n_ids)

  worker_fun <- function(ii) {
    fit_cr_one_grid(
      eco_name = ids[ii],
      grid.1d = grid.1d,
      rs_data_35 = rs_data_35,
      field_data = field_data,
      old_forest_all = old_forest_all,
      scenario = scenario,
      uncertainty_source = uncertainty_source,
      agb_factor_rs = agb_factor_rs,
      agb_factor_old = agb_factor_old,
      age_shift_rs = age_shift_rs,
      field_sample_frac = field_sample_frac,
      field_strata_cols = field_strata_cols,
      do_bootstrap_age_bins = do_bootstrap_age_bins,
      do_bootstrap_old_forest = do_bootstrap_old_forest,
      seed = seed_base + ii,
      return_diagnostics = return_diagnostics,
      carbon_fraction = carbon_fraction,
      max_age = max_age,
      fit_age_max = fit_age_max,
      age_bin_width = age_bin_width,
      A_quantile = A_quantile
    )
  }

  if (isTRUE(use_parallel) && future::nbrOfWorkers() > 1) {
    message_time("Parallel run started. Per-grid progress messages are disabled in future/multisession mode.")
    out <- future_lapply(seq_along(ids), worker_fun, future.seed = TRUE)
  } else {
    out <- vector("list", n_ids)
    n_success <- 0L
    n_failed <- 0L

    for (ii in seq_along(ids)) {
      out[[ii]] <- worker_fun(ii)

      param_i <- out[[ii]]$param
      status_i <- tryCatch(param_i$status[1], error = function(e) NA_character_)
      if (!is.na(status_i) && identical(status_i, "success")) {
        n_success <- n_success + 1L
      } else {
        n_failed <- n_failed + 1L
      }

      if (isTRUE(print_progress_local) &&
          should_print_progress(ii, n_ids, every_n = progress_every_n_local, every_pct = progress_every_pct_local)) {
        print_run_progress(ii, n_ids, param_i, scenario, uncertainty_source, start_time)
        message_time("Current fit counts | success=", n_success, " | failed=", n_failed)
      }
    }
  }

  param_out <- bind_rows(lapply(out, `[[`, "param"))
  age_bins_out <- bind_rows(lapply(out, `[[`, "age_bins"))
  growth_curve_out <- bind_rows(lapply(out, `[[`, "growth_curve"))

  elapsed_total <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  n_success_total <- sum(param_out$status == "success", na.rm = TRUE)
  n_failed_total <- sum(param_out$status == "failed", na.rm = TRUE)

  message_time(
    "Finished scenario: ", scenario,
    " | source: ", uncertainty_source,
    " | success=", n_success_total,
    " | failed=", n_failed_total,
    " | elapsed=", format_elapsed(elapsed_total)
  )

  list(
    param = param_out,
    age_bins = age_bins_out,
    growth_curve = growth_curve_out
  )
}

filter_valid_curves <- function(df, bad_ids = character(0)) {
  df %>%
    filter(
      status == "success",
      is.finite(R_square), R_square > valid_R2_min,
      is.finite(fit_A), fit_A > 0,
      is.finite(fit_k), fit_k > valid_k_min, fit_k < valid_k_max,
      is.finite(fit_m), fit_m > valid_m_min, fit_m < valid_m_max
    ) %>%
    filter(!id %in% bad_ids)
}

safe_pct_change <- function(x, base) {
  ifelse(is.finite(base) & abs(base) > 1e-12, 100 * (x - base) / base, NA_real_)
}

calc_relative_change <- function(uncertainty_df, baseline_valid) {
  base_cols <- baseline_valid %>%
    select(
      id,
      fit_A, fit_k, fit_m, R_square,
      G_0_20, G_20_100, G_100_200, G_100_300, G_peak, Age_peak,
      AGC_20, AGC_100, AGC_200, AGC_300
    ) %>%
    rename_with(~ paste0(.x, "_base"), -id)

  uncertainty_df %>%
    inner_join(base_cols, by = "id") %>%
    mutate(
      d_fit_A_pct = safe_pct_change(fit_A, fit_A_base),
      d_fit_k_pct = safe_pct_change(fit_k, fit_k_base),
      d_fit_m_pct = safe_pct_change(fit_m, fit_m_base),
      d_G_0_20_pct = safe_pct_change(G_0_20, G_0_20_base),
      d_G_20_100_pct = safe_pct_change(G_20_100, G_20_100_base),
      d_G_100_200_pct = safe_pct_change(G_100_200, G_100_200_base),
      d_G_100_300_pct = safe_pct_change(G_100_300, G_100_300_base),
      d_G_peak_pct = safe_pct_change(G_peak, G_peak_base),
      d_Age_peak_year = Age_peak - Age_peak_base,
      d_AGC_20_pct = safe_pct_change(AGC_20, AGC_20_base),
      d_AGC_100_pct = safe_pct_change(AGC_100, AGC_100_base),
      d_AGC_200_pct = safe_pct_change(AGC_200, AGC_200_base),
      d_AGC_300_pct = safe_pct_change(AGC_300, AGC_300_base)
    )
}

summarise_uncertainty_changes <- function(change_df) {
  metric_cols <- c(
    "d_fit_A_pct", "d_fit_k_pct", "d_fit_m_pct",
    "d_G_0_20_pct", "d_G_20_100_pct", "d_G_100_200_pct", "d_G_100_300_pct",
    "d_G_peak_pct", "d_Age_peak_year",
    "d_AGC_20_pct", "d_AGC_100_pct", "d_AGC_200_pct", "d_AGC_300_pct"
  )

  change_df %>%
    group_by(uncertainty_source, scenario) %>%
    summarise(
      n_grid = n_distinct(id),
      across(
        all_of(metric_cols),
        list(
          median = ~ median(.x, na.rm = TRUE),
          mean = ~ mean(.x, na.rm = TRUE),
          sd = ~ sd(.x, na.rm = TRUE),
          p025 = ~ quantile(.x, 0.025, na.rm = TRUE),
          p25 = ~ quantile(.x, 0.25, na.rm = TRUE),
          p75 = ~ quantile(.x, 0.75, na.rm = TRUE),
          p975 = ~ quantile(.x, 0.975, na.rm = TRUE)
        ),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    )
}

summarise_absolute_uncertainty <- function(valid_df) {
  valid_df %>%
    group_by(uncertainty_source, scenario) %>%
    summarise(
      n_grid = n_distinct(id),
      across(
        c(fit_A, fit_k, fit_m, G_0_20, G_20_100, G_100_200, G_100_300, G_peak, Age_peak,
          AGC_20, AGC_100, AGC_200, AGC_300),
        list(
          median = ~ median(.x, na.rm = TRUE),
          mean = ~ mean(.x, na.rm = TRUE),
          sd = ~ sd(.x, na.rm = TRUE),
          p025 = ~ quantile(.x, 0.025, na.rm = TRUE),
          p975 = ~ quantile(.x, 0.975, na.rm = TRUE)
        ),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    )
}

estimate_variance_contribution <- function(change_df) {
  metric_cols <- c(
    "d_fit_A_pct", "d_fit_k_pct", "d_fit_m_pct",
    "d_G_0_20_pct", "d_G_20_100_pct", "d_G_100_200_pct", "d_G_100_300_pct",
    "d_G_peak_pct", "d_AGC_20_pct", "d_AGC_100_pct", "d_AGC_200_pct", "d_AGC_300_pct"
  )

  var_by_source <- change_df %>%
    filter(uncertainty_source %in% c("A_AGB_scalar", "B_age_shift", "C_model_fitting_bootstrap", "D_field_subsample")) %>%
    group_by(uncertainty_source, id) %>%
    summarise(
      across(all_of(metric_cols), ~ var(.x, na.rm = TRUE), .names = "var_{.col}"),
      .groups = "drop"
    ) %>%
    group_by(uncertainty_source) %>%
    summarise(
      across(starts_with("var_"), ~ mean(.x, na.rm = TRUE)),
      .groups = "drop"
    )

  long <- var_by_source %>%
    pivot_longer(starts_with("var_"), names_to = "metric", values_to = "mean_variance") %>%
    mutate(metric = sub("^var_", "", metric)) %>%
    group_by(metric) %>%
    mutate(relative_contribution_pct = 100 * mean_variance / sum(mean_variance, na.rm = TRUE)) %>%
    ungroup()

  long
}

write_run_outputs <- function(prefix, run, valid = NULL, change = NULL, summary_change = NULL, summary_abs = NULL) {
  write.csv(run$param, file.path(out_dir, paste0(prefix, "_all.csv")), row.names = FALSE)
  if (!is.null(valid)) write.csv(valid, file.path(out_dir, paste0(prefix, "_valid.csv")), row.names = FALSE)
  if (!is.null(change)) write.csv(change, file.path(out_dir, paste0(prefix, "_relative_change_vs_baseline.csv")), row.names = FALSE)
  if (!is.null(summary_change)) write.csv(summary_change, file.path(out_dir, paste0(prefix, "_summary_relative_change.csv")), row.names = FALSE)
  if (!is.null(summary_abs)) write.csv(summary_abs, file.path(out_dir, paste0(prefix, "_summary_absolute.csv")), row.names = FALSE)
}

# ============================================================
# 2. LOAD DATA
# ============================================================

set.seed(seed_global)
message_time("Loading input data")

grid.1d <- st_read(path_grid, quiet = TRUE)
rs_data_35 <- safe_read_csv(path_rs)
old_forest_all <- safe_read_csv(path_old)
field_data <- safe_read_csv(path_field)

# Optional Savannah additions from your script.
if (use_savannah) {
  if (file.exists(path_rs_sav)) {
    rs_sav <- safe_read_csv(path_rs_sav)
    rs_data_35 <- bind_common_rows_safely(rs_data_35, rs_sav)
    rm(rs_sav)
  } else {
    warning("use_savannah = TRUE, but path_rs_sav does not exist: ", path_rs_sav)
  }

  if (file.exists(path_old_sav)) {
    old_sav <- safe_read_csv(path_old_sav)
    old_forest_all <- bind_common_rows_safely(old_forest_all, old_sav)
    rm(old_sav)
  } else {
    warning("use_savannah = TRUE, but path_old_sav does not exist: ", path_old_sav)
  }
}

std <- standardize_input_tables(rs_data_35, old_forest_all, field_data, grid.1d)
rs_data_35 <- std$rs_data_35
old_forest_all <- std$old_forest_all
field_data <- std$field_data
grid.1d <- std$grid.1d
rm(std)

# Bad IDs.
bad_ids <- character(0)
if (!is.null(path_bad_ids) && file.exists(path_bad_ids)) {
  bad_ids_df <- safe_read_csv(path_bad_ids)
  if ("id" %in% names(bad_ids_df)) bad_ids <- as.character(bad_ids_df$id)
}

# IDs to fit: original logic used unique(c(rs_data_35$id, field_data$id)).
ids <- unique(c(as.character(rs_data_35$id), as.character(field_data$id)))
ids <- ids[!is.na(ids)]
ids <- ids[ids %in% as.character(grid.1d$id)]

if (quick_test) ids <- ids[seq_len(min(length(ids), quick_test_n_ids))]

field_strata_cols <- intersect(field_candidate_strata_cols, names(field_data))
message_time("Field strata columns used for D: ", ifelse(length(field_strata_cols) == 0, "age_class only", paste(field_strata_cols, collapse = ", ")))
message_time("Number of IDs to fit: ", length(ids))
message_time("Number of bad IDs to remove after fitting: ", length(bad_ids))

# Optional fast serial representation. This is usually much faster than dplyr filtering
# because each grid queries only nearby 1-degree lon/lat bins instead of scanning
# the full RS/old/field tables. It still uses n_workers = 1.
if (isTRUE(use_fast_datatable)) {
  fast_tables <- prepare_fast_tables(
    grid.1d = grid.1d,
    rs_data_35 = rs_data_35,
    old_forest_all = old_forest_all,
    field_data = field_data,
    field_strata_cols = field_strata_cols
  )

  grid.1d <- fast_tables$grid_bbox
  rs_data_35 <- fast_tables$rs_dt
  old_forest_all <- fast_tables$old_dt
  field_data <- fast_tables$field_dt
  rm(fast_tables)
  gc()
}

# Parallel plan.
# IMPORTANT: with multisession on Windows, large objects are copied to each worker.
# Start with allow_future_parallel = FALSE. After confirming baseline works, you can
# try allow_future_parallel = TRUE with 2 workers, but only if RAM is sufficient.
if (isTRUE(allow_future_parallel) && n_workers > 1) {
  options(future.globals.maxSize = future_globals_max_gb * 1024^3)
  future::plan(future::multisession, workers = n_workers)
  message_time("Future parallel enabled with ", n_workers, " workers; future.globals.maxSize = ", future_globals_max_gb, " GiB")
} else {
  future::plan(future::sequential)
  message_time("Future parallel disabled; using base lapply/serial execution to avoid copying multi-GB tables to workers")
}

# ============================================================
# 3. BASELINE: replicate original 1-degree fitting
# ============================================================

baseline_run <- run_fit_for_ids(
  ids = ids,
  grid.1d = grid.1d,
  rs_data_35 = rs_data_35,
  field_data = field_data,
  old_forest_all = old_forest_all,
  scenario = "baseline",
  uncertainty_source = "baseline",
  seed_base = seed_global,
  return_diagnostics = TRUE,
  carbon_fraction = carbon_fraction,
  max_age = max_age,
  fit_age_max = fit_age_max,
  age_bin_width = age_bin_width,
  A_quantile = A_quantile
)

baseline_valid <- filter_valid_curves(baseline_run$param, bad_ids = bad_ids)

# Run uncertainty only for baseline-valid grid cells.
# This is the scientifically relevant set for RF training and avoids spending time
# refitting cells that already failed or will be removed before downscaling.
ids_uncertainty <- unique(as.character(baseline_valid$id))
message_time("Number of baseline-valid IDs used for A-D uncertainty: ", length(ids_uncertainty))

# Baseline growth curve output, including median AGB points like your original combined_growth_df.
baseline_median_points <- baseline_run$age_bins %>%
  filter(id %in% baseline_run$param$id[baseline_run$param$status == "success"]) %>%
  transmute(
    id = id,
    Age = Age_mid,
    Growth = Median_agb,
    Type = "Median_agb"
  )

baseline_combined_growth_df <- bind_rows(
  baseline_run$growth_curve,
  baseline_median_points
)

write.csv(baseline_run$param, file.path(out_dir, "baseline_curve_param_all.csv"), row.names = FALSE)
write.csv(baseline_valid, file.path(out_dir, "baseline_curve_param_valid.csv"), row.names = FALSE)
write.csv(baseline_run$age_bins, file.path(out_dir, "baseline_age_bin_medians.csv"), row.names = FALSE)
write.csv(baseline_combined_growth_df, file.path(out_dir, "baseline_combined_growth_df.csv"), row.names = FALSE)

message_time("Baseline fits completed. Success = ", sum(baseline_run$param$status == "success"),
             "; valid after filtering = ", nrow(baseline_valid))

# ============================================================
# 4. A. AGB PRODUCT / AGB MAGNITUDE UNCERTAINTY
# ============================================================

# A1. Scalar perturbation: perturb RS biomass and old-forest biomass used for A_value.
agb_scalar_scenarios <- tibble(
  scenario = c("AGB_m20", "AGB_m10", "AGB_m05", "AGB_p05", "AGB_p10", "AGB_p20"),
  agb_factor = c(0.80, 0.90, 0.95, 1.05, 1.10, 1.20)
)

A_scalar_runs <- vector("list", nrow(agb_scalar_scenarios))

for (s in seq_len(nrow(agb_scalar_scenarios))) {
  scen <- agb_scalar_scenarios[s, ]
  message_time("A scalar scenario ", s, "/", nrow(agb_scalar_scenarios), ": ", scen$scenario, " | agb_factor=", scen$agb_factor)
  A_scalar_runs[[s]] <- run_fit_for_ids(
    ids = ids_uncertainty,
    grid.1d = grid.1d,
    rs_data_35 = rs_data_35,
    field_data = field_data,
    old_forest_all = old_forest_all,
    scenario = scen$scenario,
    uncertainty_source = "A_AGB_scalar",
    agb_factor_rs = scen$agb_factor,
    agb_factor_old = scen$agb_factor,
    seed_base = seed_global + 100000 + s * 1000,
    return_diagnostics = FALSE,
    carbon_fraction = carbon_fraction,
    max_age = max_age,
    fit_age_max = fit_age_max,
    age_bin_width = age_bin_width,
    A_quantile = A_quantile
  )$param
}

A_scalar_all <- bind_rows(A_scalar_runs)
A_scalar_valid <- filter_valid_curves(A_scalar_all, bad_ids = bad_ids)
A_scalar_change <- calc_relative_change(A_scalar_valid, baseline_valid)
A_scalar_summary_change <- summarise_uncertainty_changes(A_scalar_change)
A_scalar_summary_abs <- summarise_absolute_uncertainty(A_scalar_valid)

write.csv(A_scalar_all, file.path(out_dir, "A_AGB_scalar_all.csv"), row.names = FALSE)
write.csv(A_scalar_valid, file.path(out_dir, "A_AGB_scalar_valid.csv"), row.names = FALSE)
write.csv(A_scalar_change, file.path(out_dir, "A_AGB_scalar_relative_change_vs_baseline.csv"), row.names = FALSE)
write.csv(A_scalar_summary_change, file.path(out_dir, "A_AGB_scalar_summary_relative_change.csv"), row.names = FALSE)
write.csv(A_scalar_summary_abs, file.path(out_dir, "A_AGB_scalar_summary_absolute.csv"), row.names = FALSE)

# #A2. Optional alternative AGB product comparison.
# A_product_all <- tibble()
# if (length(alternative_agb_products) > 0) {
  # A_product_runs <- list()
  # pp <- 1
  # for (prod_name in names(alternative_agb_products)) {
    # prod <- alternative_agb_products[[prod_name]]
    # if (!file.exists(prod$rs_path) || !file.exists(prod$old_path)) {
      # warning("Skipping alternative product ", prod_name, ": file missing")
      # next
    # }

    # rs_alt <- safe_read_csv(prod$rs_path)
    # old_alt <- safe_read_csv(prod$old_path)
    # std_alt <- standardize_input_tables(rs_alt, old_alt, field_data, grid.1d)
    # rs_alt <- std_alt$rs_data_35
    # old_alt <- std_alt$old_forest_all

    # A_product_runs[[prod_name]] <- run_fit_for_ids(
      # ids = ids_uncertainty,
      # grid.1d = grid.1d,
      # rs_data_35 = rs_alt,
      # field_data = field_data,
      # old_forest_all = old_alt,
      # scenario = paste0("AGB_product_", prod_name),
      # uncertainty_source = "A_AGB_alternative_product",
      # seed_base = seed_global + 200000 + pp * 1000,
      # return_diagnostics = FALSE,
      # carbon_fraction = carbon_fraction,
      # max_age = max_age,
      # fit_age_max = fit_age_max,
      # age_bin_width = age_bin_width,
      # A_quantile = A_quantile
    # )$param
    # pp <- pp + 1
  # }

  # A_product_all <- bind_rows(A_product_runs)
  # if (nrow(A_product_all) > 0) {
    # A_product_valid <- filter_valid_curves(A_product_all, bad_ids = bad_ids)
    # A_product_change <- calc_relative_change(A_product_valid, baseline_valid)
    # write.csv(A_product_all, file.path(out_dir, "A_AGB_alternative_product_all.csv"), row.names = FALSE)
    # write.csv(A_product_valid, file.path(out_dir, "A_AGB_alternative_product_valid.csv"), row.names = FALSE)
    # write.csv(A_product_change, file.path(out_dir, "A_AGB_alternative_product_relative_change_vs_baseline.csv"), row.names = FALSE)
    # write.csv(summarise_uncertainty_changes(A_product_change), file.path(out_dir, "A_AGB_alternative_product_summary_relative_change.csv"), row.names = FALSE)
  # }
# }

# ============================================================
# 5. B. DISTURBANCE-YEAR / FOREST-AGE UNCERTAINTY
# ============================================================

age_scenarios <- tibble(
  scenario = c("Age_m5", "Age_m3", "Age_m1", "Age_p1", "Age_p3", "Age_p5"),
  age_shift = c(-5, -3, -1, 1, 3, 5)
)

B_age_runs <- vector("list", nrow(age_scenarios))

for (s in seq_len(nrow(age_scenarios))) {
  scen <- age_scenarios[s, ]
  message_time("B age scenario ", s, "/", nrow(age_scenarios), ": ", scen$scenario, " | age_shift=", scen$age_shift)
  B_age_runs[[s]] <- run_fit_for_ids(
    ids = ids_uncertainty,
    grid.1d = grid.1d,
    rs_data_35 = rs_data_35,
    field_data = field_data,
    old_forest_all = old_forest_all,
    scenario = scen$scenario,
    uncertainty_source = "B_age_shift",
    age_shift_rs = scen$age_shift,
    seed_base = seed_global + 300000 + s * 1000,
    return_diagnostics = FALSE,
    carbon_fraction = carbon_fraction,
    max_age = max_age,
    fit_age_max = fit_age_max,
    age_bin_width = age_bin_width,
    A_quantile = A_quantile
  )$param
}

B_age_all <- bind_rows(B_age_runs)
B_age_valid <- filter_valid_curves(B_age_all, bad_ids = bad_ids)
B_age_change <- calc_relative_change(B_age_valid, baseline_valid)
B_age_summary_change <- summarise_uncertainty_changes(B_age_change)
B_age_summary_abs <- summarise_absolute_uncertainty(B_age_valid)

write.csv(B_age_all, file.path(out_dir, "B_age_shift_all.csv"), row.names = FALSE)
write.csv(B_age_valid, file.path(out_dir, "B_age_shift_valid.csv"), row.names = FALSE)
write.csv(B_age_change, file.path(out_dir, "B_age_shift_relative_change_vs_baseline.csv"), row.names = FALSE)
write.csv(B_age_summary_change, file.path(out_dir, "B_age_shift_summary_relative_change.csv"), row.names = FALSE)
write.csv(B_age_summary_abs, file.path(out_dir, "B_age_shift_summary_absolute.csv"), row.names = FALSE)

# ============================================================
# 6. C. MODEL-FITTING UNCERTAINTY
# ============================================================

# Bootstrap age-bin medians and old-forest sample used for A_value.
# This captures uncertainty in fitted k/m and in the externally estimated A_value.
C_fit_runs <- vector("list", n_boot_fit)

for (b in seq_len(n_boot_fit)) {
  message_time("C fitting bootstrap iteration ", b, "/", n_boot_fit)
  C_fit_runs[[b]] <- run_fit_for_ids(
    ids = ids_uncertainty,
    grid.1d = grid.1d,
    rs_data_35 = rs_data_35,
    field_data = field_data,
    old_forest_all = old_forest_all,
    scenario = paste0("fit_boot_", sprintf("%03d", b)),
    uncertainty_source = "C_model_fitting_bootstrap",
    do_bootstrap_age_bins = TRUE,
    do_bootstrap_old_forest = TRUE,
    seed_base = seed_global + 400000 + b * 1000,
    return_diagnostics = FALSE,
    carbon_fraction = carbon_fraction,
    max_age = max_age,
    fit_age_max = fit_age_max,
    age_bin_width = age_bin_width,
    A_quantile = A_quantile
  )$param
}

C_fit_all <- bind_rows(C_fit_runs)
C_fit_valid <- filter_valid_curves(C_fit_all, bad_ids = bad_ids)
C_fit_change <- calc_relative_change(C_fit_valid, baseline_valid)
C_fit_summary_change <- summarise_uncertainty_changes(C_fit_change)
C_fit_summary_abs <- summarise_absolute_uncertainty(C_fit_valid)

write.csv(C_fit_all, file.path(out_dir, "C_model_fitting_bootstrap_all.csv"), row.names = FALSE)
write.csv(C_fit_valid, file.path(out_dir, "C_model_fitting_bootstrap_valid.csv"), row.names = FALSE)
write.csv(C_fit_change, file.path(out_dir, "C_model_fitting_bootstrap_relative_change_vs_baseline.csv"), row.names = FALSE)
write.csv(C_fit_summary_change, file.path(out_dir, "C_model_fitting_bootstrap_summary_relative_change.csv"), row.names = FALSE)
write.csv(C_fit_summary_abs, file.path(out_dir, "C_model_fitting_bootstrap_summary_absolute.csv"), row.names = FALSE)

# ============================================================
# 7. D. FIELD-DATA GEOGRAPHIC / AGE-CLASS BIAS
# ============================================================

D_field_runs <- vector("list", n_boot_field)

for (b in seq_len(n_boot_field)) {
  message_time("D field subsampling iteration ", b, "/", n_boot_field)
  D_field_runs[[b]] <- run_fit_for_ids(
    ids = ids_uncertainty,
    grid.1d = grid.1d,
    rs_data_35 = rs_data_35,
    field_data = field_data,
    old_forest_all = old_forest_all,
    scenario = paste0("field_subsample_", sprintf("%03d", b)),
    uncertainty_source = "D_field_subsample",
    field_sample_frac = 0.75,
    field_strata_cols = field_strata_cols,
    seed_base = seed_global + 500000 + b * 1000,
    return_diagnostics = FALSE,
    carbon_fraction = carbon_fraction,
    max_age = max_age,
    fit_age_max = fit_age_max,
    age_bin_width = age_bin_width,
    A_quantile = A_quantile
  )$param
}

D_field_all <- bind_rows(D_field_runs)
D_field_valid <- filter_valid_curves(D_field_all, bad_ids = bad_ids)
D_field_change <- calc_relative_change(D_field_valid, baseline_valid)
D_field_summary_change <- summarise_uncertainty_changes(D_field_change)
D_field_summary_abs <- summarise_absolute_uncertainty(D_field_valid)

write.csv(D_field_all, file.path(out_dir, "D_field_subsample_all.csv"), row.names = FALSE)
write.csv(D_field_valid, file.path(out_dir, "D_field_subsample_valid.csv"), row.names = FALSE)
write.csv(D_field_change, file.path(out_dir, "D_field_subsample_relative_change_vs_baseline.csv"), row.names = FALSE)
write.csv(D_field_summary_change, file.path(out_dir, "D_field_subsample_summary_relative_change.csv"), row.names = FALSE)
write.csv(D_field_summary_abs, file.path(out_dir, "D_field_subsample_summary_absolute.csv"), row.names = FALSE)

# ============================================================
# 8. COMBINED A-D MONTE CARLO UNCERTAINTY
# ============================================================
# Combined draw assumptions:
#   - AGB factor: truncated normal around 1, sd = 0.10, bounds [0.8, 1.2]
#   - Age shift: discrete draw from -5, -3, -1, 0, +1, +3, +5 years
#   - Field data: 75% stratified subsampling
#   - Model fitting: bootstrap age-bin medians and old-forest sample

draw_truncated_normal <- function(mean = 1, sd = 0.10, lower = 0.8, upper = 1.2) {
  x <- rnorm(1, mean = mean, sd = sd)
  max(lower, min(upper, x))
}

combined_runs <- vector("list", n_combined_mc)
combined_draws <- vector("list", n_combined_mc)

for (b in seq_len(n_combined_mc)) {

  message_time("Combined A-D Monte Carlo iteration ", b, "/", n_combined_mc)

  set.seed(seed_global + 600000 + b)

  agb_factor_b <- draw_truncated_normal(mean = 1, sd = 0.10, lower = 0.8, upper = 1.2)
  age_shift_b <- sample(c(-5, -3, -1, 0, 1, 3, 5), size = 1)

  scenario_b <- paste0("combined_MC_", sprintf("%03d", b))

  combined_draws[[b]] <- tibble(
    iteration = b,
    scenario = scenario_b,
    agb_factor = agb_factor_b,
    age_shift = age_shift_b,
    field_sample_frac = 0.75,
    bootstrap_age_bins = TRUE,
    bootstrap_old_forest = TRUE
  )

  combined_runs[[b]] <- tryCatch({

    run_fit_for_ids(
      ids = ids_uncertainty,
      grid.1d = grid.1d,
      rs_data_35 = rs_data_35,
      field_data = field_data,
      old_forest_all = old_forest_all,
      scenario = scenario_b,
      uncertainty_source = "combined_A_D_MC",
      agb_factor_rs = agb_factor_b,
      agb_factor_old = agb_factor_b,
      age_shift_rs = age_shift_b,
      field_sample_frac = 0.75,
      field_strata_cols = field_strata_cols,
      do_bootstrap_age_bins = TRUE,
      do_bootstrap_old_forest = TRUE,
      seed_base = seed_global + 700000 + b * 1000,
      return_diagnostics = FALSE,
      carbon_fraction = carbon_fraction,
      max_age = max_age,
      fit_age_max = fit_age_max,
      age_bin_width = age_bin_width,
      A_quantile = A_quantile
    )$param

  }, error = function(e) {

    message_time(
      "ERROR in combined MC iteration ", b,
      " | scenario=", scenario_b,
      " | ", conditionMessage(e)
    )

    tibble(
      id = NA_character_,
      scenario = scenario_b,
      uncertainty_source = "combined_A_D_MC",
      status = "scenario_failed",
      fail_reason = conditionMessage(e)
    )
  })

  # Save partial results after every iteration.
  write.csv(
    bind_rows(combined_runs),
    file.path(out_dir, "combined_A_D_MC_all_partial.csv"),
    row.names = FALSE
  )

  write.csv(
    bind_rows(combined_draws),
    file.path(out_dir, "combined_A_D_MC_draws_partial.csv"),
    row.names = FALSE
  )
}

combined_draws_df <- bind_rows(combined_draws)

combined_all <- bind_rows(combined_runs)

# Remove completely failed scenario rows before normal filtering.
combined_all_success <- combined_all %>%
  filter(!is.na(id))

combined_all <- combined_all_success %>%
  left_join(combined_draws_df, by = "scenario")

combined_valid <- filter_valid_curves(combined_all, bad_ids = bad_ids)
combined_change <- calc_relative_change(combined_valid, baseline_valid)
combined_summary_change <- summarise_uncertainty_changes(combined_change)
combined_summary_abs <- summarise_absolute_uncertainty(combined_valid)

write.csv(combined_draws_df, file.path(out_dir, "combined_A_D_MC_draws.csv"), row.names = FALSE)
write.csv(combined_all, file.path(out_dir, "combined_A_D_MC_all.csv"), row.names = FALSE)
write.csv(combined_valid, file.path(out_dir, "combined_A_D_MC_valid.csv"), row.names = FALSE)
write.csv(combined_change, file.path(out_dir, "combined_A_D_MC_relative_change_vs_baseline.csv"), row.names = FALSE)
write.csv(combined_summary_change, file.path(out_dir, "combined_A_D_MC_summary_relative_change.csv"), row.names = FALSE)
write.csv(combined_summary_abs, file.path(out_dir, "combined_A_D_MC_summary_absolute.csv"), row.names = FALSE)



# ============================================================
# 8. COMBINED A-D MONTE CARLO UNCERTAINTY
# ============================================================

# Combined draw assumptions:
  # - AGB factor: truncated normal around 1, sd = 0.10, bounds [0.8, 1.2]
  # - Age shift: discrete draw from -5, -3, -1, 0, +1, +3, +5 years
  # - Field data: 75% stratified subsampling
  # - Model fitting: bootstrap age-bin medians and old-forest sample

# draw_truncated_normal <- function(mean = 1, sd = 0.10, lower = 0.8, upper = 1.2) {
  # x <- rnorm(1, mean = mean, sd = sd)
  # max(lower, min(upper, x))
# }

# combined_runs <- vector("list", n_combined_mc)
# combined_draws <- vector("list", n_combined_mc)

# for (b in seq_len(n_combined_mc)) {
  # message_time("Combined A-D Monte Carlo iteration ", b, "/", n_combined_mc)
  # set.seed(seed_global + 600000 + b)
  # agb_factor_b <- draw_truncated_normal(mean = 1, sd = 0.10, lower = 0.8, upper = 1.2)
  # age_shift_b <- sample(c(-5, -3, -1, 0, 1, 3, 5), size = 1)

  # combined_draws[[b]] <- tibble(
    # iteration = b,
    # scenario = paste0("combined_MC_", sprintf("%03d", b)),
    # agb_factor = agb_factor_b,
    # age_shift = age_shift_b,
    # field_sample_frac = 0.75,
    # bootstrap_age_bins = TRUE,
    # bootstrap_old_forest = TRUE
  # )

  # combined_runs[[b]] <- run_fit_for_ids(
    # ids = ids_uncertainty,
    # grid.1d = grid.1d,
    # rs_data_35 = rs_data_35,
    # field_data = field_data,
    # old_forest_all = old_forest_all,
    # scenario = paste0("combined_MC_", sprintf("%03d", b)),
    # uncertainty_source = "combined_A_D_MC",
    # agb_factor_rs = agb_factor_b,
    # agb_factor_old = agb_factor_b,
    # age_shift_rs = age_shift_b,
    # field_sample_frac = 0.75,
    # field_strata_cols = field_strata_cols,
    # do_bootstrap_age_bins = TRUE,
    # do_bootstrap_old_forest = TRUE,
    # seed_base = seed_global + 700000 + b * 1000,
    # return_diagnostics = FALSE,
    # carbon_fraction = carbon_fraction,
    # max_age = max_age,
    # fit_age_max = fit_age_max,
    # age_bin_width = age_bin_width,
    # A_quantile = A_quantile
  # )$param
# }

# combined_draws_df <- bind_rows(combined_draws)
# combined_all <- bind_rows(combined_runs) %>%
  # left_join(combined_draws_df, by = "scenario")

# combined_valid <- filter_valid_curves(combined_all, bad_ids = bad_ids)
# combined_change <- calc_relative_change(combined_valid, baseline_valid)
# combined_summary_change <- summarise_uncertainty_changes(combined_change)
# combined_summary_abs <- summarise_absolute_uncertainty(combined_valid)

# write.csv(combined_draws_df, file.path(out_dir, "combined_A_D_MC_draws.csv"), row.names = FALSE)
# write.csv(combined_all, file.path(out_dir, "combined_A_D_MC_all.csv"), row.names = FALSE)
# write.csv(combined_valid, file.path(out_dir, "combined_A_D_MC_valid.csv"), row.names = FALSE)
# write.csv(combined_change, file.path(out_dir, "combined_A_D_MC_relative_change_vs_baseline.csv"), row.names = FALSE)
# write.csv(combined_summary_change, file.path(out_dir, "combined_A_D_MC_summary_relative_change.csv"), row.names = FALSE)
# write.csv(combined_summary_abs, file.path(out_dir, "combined_A_D_MC_summary_absolute.csv"), row.names = FALSE)

# ============================================================
# 9. COMBINED SUMMARIES ACROSS SOURCES
# ============================================================

all_valid <- bind_rows(
  A_scalar_valid,
  if (exists("A_product_valid")) A_product_valid else tibble(),
  B_age_valid,
  C_fit_valid,
  D_field_valid,
  combined_valid
)

all_change <- bind_rows(
  A_scalar_change,
  if (exists("A_product_change")) A_product_change else tibble(),
  B_age_change,
  C_fit_change,
  D_field_change,
  combined_change
)

all_summary_change <- summarise_uncertainty_changes(all_change)
all_summary_abs <- summarise_absolute_uncertainty(all_valid)
variance_contribution <- estimate_variance_contribution(all_change)

write.csv(all_valid, file.path(out_dir, "uncertainty_A_D_all_valid_combined.csv"), row.names = FALSE)
write.csv(all_change, file.path(out_dir, "uncertainty_A_D_all_relative_change_vs_baseline.csv"), row.names = FALSE)
write.csv(all_summary_change, file.path(out_dir, "uncertainty_A_D_summary_relative_change_all_sources.csv"), row.names = FALSE)
write.csv(all_summary_abs, file.path(out_dir, "uncertainty_A_D_summary_absolute_all_sources.csv"), row.names = FALSE)
write.csv(variance_contribution, file.path(out_dir, "uncertainty_A_D_variance_contribution.csv"), row.names = FALSE)

# Save workspace metadata.
metadata <- list(
  date = Sys.time(),
  base_dir = base_dir,
  out_dir = out_dir,
  n_ids = length(ids),
  n_workers = n_workers,
  n_boot_fit = n_boot_fit,
  n_boot_field = n_boot_field,
  n_combined_mc = n_combined_mc,
  carbon_fraction = carbon_fraction,
  max_age = max_age,
  fit_age_max = fit_age_max,
  age_bin_width = age_bin_width,
  A_quantile = A_quantile,
  valid_R2_min = valid_R2_min,
  valid_k_min = valid_k_min,
  valid_k_max = valid_k_max,
  valid_m_min = valid_m_min,
  valid_m_max = valid_m_max,
  field_strata_cols = field_strata_cols
)
saveRDS(metadata, file.path(out_dir, "run_metadata.rds"))

message_time("All A-D uncertainty analyses completed. Outputs saved to: ", out_dir)

# Reset future plan.
future::plan(future::sequential)
