# ============================================================
# Chapman-Richards growth curve fitting in 1-degree cells
#
# Fits AGB(t) = A * (1 - exp(-k t))^m in every 1-degree cell (Methods 1.1-1.2).
#
# Fitting logic:
#   - RS young-forest data: cell bbox +/- 0.5 degrees
#   - Old-forest AGB data for A: cell bbox +/- 0.5 degrees
#   - Field data: cell bbox +/- 1 degree, i.e. 3 x 3 degree window
#   - Age bins: 3-year intervals from 1 to 300 years
#   - Outlier removal: 1.5 x IQR within each age bin
#   - A fixed as the 95th percentile of old-forest biomass
#   - k and m fitted to the age-bin medians with minpack.lm::nlsLM
#   - Fit data limited to Age_mid <= 150
#
# Outputs (in out_dir):
#   curve_param_all.csv      one row per cell: status, A, k, m, R2, sample sizes, growth metrics
#   curve_param_valid.csv    cells that pass the validity filter (used for the downscaling)
#   age_bin_medians.csv      age-bin medians the curves were fitted to
#   combined_growth_df.csv   fitted curves (1-300 yr), A value and the median points, per cell
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
  library(minpack.lm)
  library(data.table)
})

# ============================================================
# 0. USER SETTINGS
# ============================================================

# ---- Paths ----
# Edit these paths to match your machine.
base_dir <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d"
out_dir  <- file.path(base_dir, "results_curve_fitting")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

path_grid  <- file.path(base_dir, "data/1d_grid/grid_world_1.shp")
path_rs    <- file.path(base_dir, "data/rs_data_35_with_location.csv")
path_old   <- file.path(base_dir, "data/old_forest_all_new_with_location.csv")
path_field <- file.path(base_dir, "data/combined_field_data.csv")   # data/field_plots/ in this repository

# Optional: cell IDs removed by hand after inspection of the fits.
path_bad_ids <- file.path(base_dir, "results_20240520_withSavanah/bad_ids.csv")

# Optional savanna samples. Set use_savannah = FALSE if already merged or not needed.
use_savannah <- TRUE
path_rs_sav  <- file.path(base_dir, "results_20240520_withSavanah/data_0524_savana_sample/rs_data_35_with_location_savannal.csv")
path_old_sav <- file.path(base_dir, "results_20240520_withSavanah/data_0524_savana_sample/old_forest_all_new_with_location_savannal2.csv")

# ---- Computation ----
# Use a small number of cells for a quick test.
quick_test <- FALSE
quick_test_n_ids <- 50

# Print status every N grid cells and at every percent step.
print_progress <- TRUE
progress_every_n <- 100
progress_every_pct <- 5

# Fast mode: data.table + 1-degree spatial bins, so each cell queries only nearby
# points instead of scanning the multi-GB tables.
use_fast_datatable <- TRUE

# ---- Model settings ----
carbon_fraction <- 0.47
max_age <- 300
fit_age_max <- 150
age_bin_width <- 3
A_quantile <- 0.95

# Validity filter.
valid_R2_min <- 0.5
valid_k_min <- 0
valid_k_max <- 0.5
valid_m_min <- 0
valid_m_max <- 10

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

print_run_progress <- function(ii, n, param_i, start_time) {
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
    "Progress | ", ii, "/", n,
    " (", sprintf("%.1f", 100 * ii / n), "%)",
    " | elapsed=", format_elapsed(elapsed),
    " | ETA=", format_elapsed(remaining),
    extra
  )
}

safe_read_csv <- function(path) {
  if (!file.exists(path)) stop("File does not exist: ", path)
  read.csv(path, stringsAsFactors = FALSE)
}

# Robust row-bind for the optional savanna files.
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


# ------------------------------------------------------------
# Fast helpers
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

prepare_fast_tables <- function(grid.1d, rs_data_35, old_forest_all, field_data) {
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

  field_dt <- make_point_dt(
    field_data,
    lon_col = "lon",
    lat_col = "lat",
    keep_cols = c("age", "biomass", "lon", "lat")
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

make_fail_param <- function(id, fail_reason) {
  tibble(
    id = as.character(id),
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
  return_diagnostics = FALSE,
  carbon_fraction = 0.47,
  max_age = 300,
  fit_age_max = 150,
  age_bin_width = 3,
  A_quantile = 0.95
) {

  eco_name <- as.character(eco_name)

  # Fast path: grid.1d is already a bbox data.table.
  # Fallback path: grid.1d is the original sf object.
  if (data.table::is.data.table(grid.1d) && all(c("id", "xmin", "xmax", "ymin", "ymax") %in% names(grid.1d))) {
    g1 <- grid.1d[.(eco_name)]
    if (nrow(g1) == 0) {
      return(list(
        param = make_fail_param(eco_name, "grid_id_not_found"),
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
        param = make_fail_param(eco_name, "grid_id_not_found"),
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
      , .(biomass = as.numeric(biomass))
    ][is.finite(biomass) & biomass > 0]
    data_eco_old <- as_tibble(data_eco_old)
  } else {
    data_eco_old <- old_forest_all %>%
      filter(
        longitude >= xmin1, longitude <= xmax1,
        latitude >= ymin1, latitude <= ymax1
      ) %>%
      filter(is.finite(biomass), biomass > 0)
  }

  # RS young forest data.
  if (data.table::is.data.table(rs_data_35) && all(c("lon_bin", "lat_bin") %in% names(rs_data_35))) {
    rs_select <- subset_window_dt(rs_data_35, "longitude", "latitude", xmin1, xmax1, ymin1, ymax1)[
      , .(
        age = pmax(1, as.numeric(age)),
        biomass = as.numeric(biomass),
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
        age = pmax(1, age),
        biomass = biomass,
        source = "RS"
      ) %>%
      filter(is.finite(age), is.finite(biomass), biomass > 0)
  }

  # Field data from 3 x 3 degree window.
  if (data.table::is.data.table(field_data) && all(c("lon_bin", "lat_bin") %in% names(field_data))) {
    field_select <- as_tibble(subset_window_dt(field_data, "lon", "lat", xmin, xmax, ymin, ymax))
  } else {
    field_select <- field_data %>%
      filter(
        lon >= xmin, lon <= xmax,
        lat >= ymin, lat <= ymax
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
      param = make_fail_param(eco_name, "too_few_old_forest_points"),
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
      param = make_fail_param(eco_name, "too_few_age_bins_after_filtering"),
      age_bins = if (return_diagnostics) age_bin_summary else tibble(),
      growth_curve = tibble()
    ))
  }

  data_fit <- age_bin_summary %>% filter(Age_mid <= fit_age_max)

  if (nrow(data_fit) <= 4) {
    return(list(
      param = make_fail_param(eco_name, "too_few_fit_age_bins_le_fit_age_max"),
      age_bins = if (return_diagnostics) age_bin_summary else tibble(),
      growth_curve = tibble()
    ))
  }

  A_value <- as.numeric(quantile(data_eco_old$biomass, probs = A_quantile, na.rm = TRUE))

  if (!is.finite(A_value) || A_value <= 0) {
    return(list(
      param = make_fail_param(eco_name, "invalid_A_value"),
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
      param = make_fail_param(eco_name, paste0("nlsLM_failed: ", fit_error)),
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

run_fit_for_ids <- function(ids, grid.1d, rs_data_35, field_data, old_forest_all) {
  n_ids <- length(ids)
  start_time <- Sys.time()
  message_time("Fitting curves | n_ids = ", n_ids)

  out <- vector("list", n_ids)
  n_success <- 0L
  n_failed <- 0L

  for (ii in seq_along(ids)) {
    out[[ii]] <- fit_cr_one_grid(
      eco_name = ids[ii],
      grid.1d = grid.1d,
      rs_data_35 = rs_data_35,
      field_data = field_data,
      old_forest_all = old_forest_all,
      return_diagnostics = TRUE,
      carbon_fraction = carbon_fraction,
      max_age = max_age,
      fit_age_max = fit_age_max,
      age_bin_width = age_bin_width,
      A_quantile = A_quantile
    )

    param_i <- out[[ii]]$param
    if (identical(param_i$status[1], "success")) {
      n_success <- n_success + 1L
    } else {
      n_failed <- n_failed + 1L
    }

    if (isTRUE(print_progress) &&
        should_print_progress(ii, n_ids, every_n = progress_every_n, every_pct = progress_every_pct)) {
      print_run_progress(ii, n_ids, param_i, start_time)
      message_time("Current fit counts | success=", n_success, " | failed=", n_failed)
    }
  }

  message_time(
    "Finished | success=", n_success,
    " | failed=", n_failed,
    " | elapsed=", format_elapsed(as.numeric(difftime(Sys.time(), start_time, units = "secs")))
  )

  list(
    param = bind_rows(lapply(out, `[[`, "param")),
    age_bins = bind_rows(lapply(out, `[[`, "age_bins")),
    growth_curve = bind_rows(lapply(out, `[[`, "growth_curve"))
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

# ============================================================
# 2. LOAD DATA
# ============================================================

message_time("Loading input data")

grid.1d <- st_read(path_grid, quiet = TRUE)
rs_data_35 <- safe_read_csv(path_rs)
old_forest_all <- safe_read_csv(path_old)
field_data <- safe_read_csv(path_field)

# Optional savanna samples.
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

# IDs to fit: every cell that holds RS or field data.
ids <- unique(c(as.character(rs_data_35$id), as.character(field_data$id)))
ids <- ids[!is.na(ids)]
ids <- ids[ids %in% as.character(grid.1d$id)]

if (quick_test) ids <- ids[seq_len(min(length(ids), quick_test_n_ids))]

message_time("Number of IDs to fit: ", length(ids))
message_time("Number of bad IDs to remove after fitting: ", length(bad_ids))

if (isTRUE(use_fast_datatable)) {
  fast_tables <- prepare_fast_tables(
    grid.1d = grid.1d,
    rs_data_35 = rs_data_35,
    old_forest_all = old_forest_all,
    field_data = field_data
  )

  grid.1d <- fast_tables$grid_bbox
  rs_data_35 <- fast_tables$rs_dt
  old_forest_all <- fast_tables$old_dt
  field_data <- fast_tables$field_dt
  rm(fast_tables)
  gc()
}

# ============================================================
# 3. FIT THE 1-DEGREE CURVES
# ============================================================

fit_run <- run_fit_for_ids(
  ids = ids,
  grid.1d = grid.1d,
  rs_data_35 = rs_data_35,
  field_data = field_data,
  old_forest_all = old_forest_all
)

fit_valid <- filter_valid_curves(fit_run$param, bad_ids = bad_ids)

# Fitted curves together with the age-bin medians they were fitted to.
median_points <- fit_run$age_bins %>%
  filter(id %in% fit_run$param$id[fit_run$param$status == "success"]) %>%
  transmute(
    id = id,
    Age = Age_mid,
    Growth = Median_agb,
    Type = "Median_agb"
  )

combined_growth_df <- bind_rows(
  fit_run$growth_curve,
  median_points
)

write.csv(fit_run$param, file.path(out_dir, "curve_param_all.csv"), row.names = FALSE)
write.csv(fit_valid, file.path(out_dir, "curve_param_valid.csv"), row.names = FALSE)
write.csv(fit_run$age_bins, file.path(out_dir, "age_bin_medians.csv"), row.names = FALSE)
write.csv(combined_growth_df, file.path(out_dir, "combined_growth_df.csv"), row.names = FALSE)

message_time("Curve fitting completed. Success = ", sum(fit_run$param$status == "success"),
             "; valid after filtering = ", nrow(fit_valid),
             ". Outputs saved to: ", out_dir)
