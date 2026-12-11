# ============================================================
# Plot uncertainty figures for 1-degree Chapman-Richards growth curves
# Built for outputs from cr_growth_uncertainty_A_D_v5_fast_serial.R
#
# Outputs:
#   1) Relative-change boxplots by uncertainty source
#   2) Median and 95% interval point-range plots
#   3) Heatmap of median absolute relative change
#   4) Combined Monte Carlo histograms
#   5) Variance-contribution bar chart
#   6) Spatial maps of combined uncertainty at 1-degree resolution
#   7) CSV summary tables used for plotting
# ============================================================

# -----------------------------
# 0. USER SETTINGS
# -----------------------------

# Folder containing outputs from v5_fast_serial.R
out_dir <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d/results_uncertainty_A_D"

# Folder for figures and tables
fig_dir <- file.path(out_dir, "figures_uncertainty")
table_dir <- file.path(out_dir, "tables_uncertainty")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)

# Set this to your 1-degree grid shapefile / gpkg / GeoJSON if you want spatial maps.
# Example:
# path_grid <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d/grid_1d.shp"
path_grid <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d/data/1d_grid/grid_world_1.shp"
# If you do not want spatial maps, leave as NA_character_.
# path_grid <- NA_character_

# Name of the ID column in the grid spatial file. It should match the 'id' column in your CSV outputs.
grid_id_col <- "id"

# Make spatial maps if path_grid is valid.
make_spatial_maps <- TRUE

# Optional: cap map color scales at this percentile to avoid one extreme cell dominating the map.
# Set to NA to use full range.
map_cap_quantile <- 0.98

# Growth metrics to plot. The script will skip metrics not present in your files.
growth_metrics <- c("G_0_20", "G_20_100", "G_100_200", "G_100_300", "G_peak")
relative_metrics <- paste0("d_", growth_metrics, "_pct")

# Figure dimensions
fig_width <- 10
fig_height <- 7
fig_dpi <- 300

# -----------------------------
# 1. PACKAGES
# -----------------------------

required_packages <- c(
  "dplyr", "tidyr", "ggplot2", "readr", "stringr", "forcats", "scales", "sf"
)

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop(
    "Missing required packages: ", paste(missing_packages, collapse = ", "),
    "\nInstall them first with install.packages(c(",
    paste(sprintf('"%s"', missing_packages), collapse = ", "), ")).",
    call. = FALSE
  )
}

library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(stringr)
library(forcats)
library(scales)
library(sf)

# -----------------------------
# 2. HELPER FUNCTIONS
# -----------------------------

message_time <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
}

read_first_existing_csv <- function(out_dir, candidates, required = FALSE, label = "file") {
  paths <- file.path(out_dir, candidates)
  existing <- paths[file.exists(paths)]

  if (length(existing) == 0) {
    if (required) {
      stop(
        "Required ", label, " not found. Tried:\n",
        paste(paths, collapse = "\n"),
        call. = FALSE
      )
    }
    message_time("Optional ", label, " not found. Skipping.")
    return(tibble())
  }

  message_time("Reading ", label, ": ", basename(existing[1]))
  readr::read_csv(existing[1], show_col_types = FALSE, progress = TRUE)
}

check_cols <- function(df, cols, label) {
  missing_cols <- setdiff(cols, names(df))
  if (length(missing_cols) > 0) {
    stop(
      label, " is missing required columns: ", paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
}

first_present <- function(candidates, available) {
  candidates[candidates %in% available]
}

safe_quantile <- function(x, p) {
  if (all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, probs = p, na.rm = TRUE, names = FALSE, type = 7))
}

safe_sd <- function(x) {
  if (sum(!is.na(x)) <= 1) return(NA_real_)
  sd(x, na.rm = TRUE)
}

safe_cv <- function(x) {
  mu <- mean(x, na.rm = TRUE)
  sig <- safe_sd(x)
  if (!is.finite(mu) || is.na(mu) || abs(mu) < .Machine$double.eps) return(NA_real_)
  100 * sig / abs(mu)
}

cap_upper <- function(x, q = 0.98) {
  if (is.na(q)) return(NULL)
  val <- safe_quantile(x, q)
  if (!is.finite(val)) return(NULL)
  c(NA_real_, val)
}

save_plot <- function(plot, filename, width = fig_width, height = fig_height, dpi = fig_dpi) {
  out_path <- file.path(fig_dir, filename)
  ggsave(out_path, plot = plot, width = width, height = height, dpi = dpi)
  message_time("Saved figure: ", out_path)
  invisible(out_path)
}

# -----------------------------
# 3. LOAD OUTPUT FILES FROM v5_fast_serial.R
# -----------------------------

message_time("Loading uncertainty outputs from: ", out_dir)

baseline_valid <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "baseline_curve_param_valid.csv",
    "baseline_valid_1d_fits.csv",
    "baseline_valid.csv"
  ),
  required = TRUE,
  label = "baseline valid curves"
)

A_scalar_change <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "A_AGB_scalar_relative_change_vs_baseline.csv",
    "A_scalar_relative_change_vs_baseline.csv"
  ),
  required = TRUE,
  label = "A scalar AGB relative-change file"
)

A_scalar_valid <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "A_AGB_scalar_valid.csv",
    "A_scalar_valid.csv"
  ),
  required = FALSE,
  label = "A scalar AGB valid file"
)

# Optional alternative AGB-product uncertainty outputs.
A_product_change <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "A_AGB_product_relative_change_vs_baseline.csv",
    "A_product_relative_change_vs_baseline.csv"
  ),
  required = FALSE,
  label = "A alternative AGB-product relative-change file"
)

A_product_valid <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "A_AGB_product_valid.csv",
    "A_product_valid.csv"
  ),
  required = FALSE,
  label = "A alternative AGB-product valid file"
)

B_age_change <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "B_age_shift_relative_change_vs_baseline.csv",
    "B_disturbance_year_relative_change_vs_baseline.csv"
  ),
  required = TRUE,
  label = "B age-shift relative-change file"
)

B_age_valid <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "B_age_shift_valid.csv",
    "B_disturbance_year_valid.csv"
  ),
  required = FALSE,
  label = "B age-shift valid file"
)

C_fit_change <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "C_model_fitting_relative_change_vs_baseline.csv",
    "C_fit_relative_change_vs_baseline.csv"
  ),
  required = TRUE,
  label = "C model-fitting relative-change file"
)

C_fit_valid <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "C_model_fitting_valid.csv",
    "C_fit_valid.csv"
  ),
  required = FALSE,
  label = "C model-fitting valid file"
)

D_field_change <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "D_field_subsample_relative_change_vs_baseline.csv",
    "D_field_bias_relative_change_vs_baseline.csv"
  ),
  required = TRUE,
  label = "D field-subsample relative-change file"
)

D_field_valid <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "D_field_subsample_valid.csv",
    "D_field_bias_valid.csv"
  ),
  required = FALSE,
  label = "D field-subsample valid file"
)

combined_change <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "combined_A_D_MC_relative_change_vs_baseline.csv",
    "combined_A_D_relative_change_vs_baseline.csv"
  ),
  required = TRUE,
  label = "combined A-D Monte Carlo relative-change file"
)

combined_valid <- read_first_existing_csv(
  out_dir,
  candidates = c(
    "combined_A_D_MC_valid.csv",
    "combined_A_D_valid.csv"
  ),
  required = TRUE,
  label = "combined A-D Monte Carlo valid file"
)

# -----------------------------
# 4. STANDARDIZE LABELS AND MAKE LONG TABLES
# -----------------------------

source_label_map <- c(
  "AGB_scalar" = "A. AGB perturbation",
  "A_AGB_scalar" = "A. AGB perturbation",
  "A_AGB_product" = "A. Alternative AGB product",
  "B_age_shift" = "B. Disturbance year / age",
  "B_disturbance_year" = "B. Disturbance year / age",
  "C_model_fitting" = "C. Model fitting",
  "C_fit" = "C. Model fitting",
  "D_field_subsample" = "D. Field data bias",
  "D_field_bias" = "D. Field data bias",
  "combined_A_D_MC" = "Combined A-D Monte Carlo",
  "combined_A_D" = "Combined A-D Monte Carlo"
)

metric_label_map <- c(
  "d_G_0_20_pct" = "0-20 years",
  "d_G_20_100_pct" = "20-100 years",
  "d_G_100_200_pct" = "100-200 years",
  "d_G_100_300_pct" = "100-300 years",
  "d_G_peak_pct" = "Peak growth"
)

metric_label_map_abs <- c(
  "G_0_20" = "0-20 years",
  "G_20_100" = "20-100 years",
  "G_100_200" = "100-200 years",
  "G_100_300" = "100-300 years",
  "G_peak" = "Peak growth"
)

all_change <- bind_rows(
  A_scalar_change,
  A_product_change,
  B_age_change,
  C_fit_change,
  D_field_change,
  combined_change
)

if (nrow(all_change) == 0) {
  stop("No relative-change uncertainty files were loaded. Check out_dir and file names.", call. = FALSE)
}

check_cols(all_change, c("id", "scenario", "uncertainty_source"), "all_change")

available_relative_metrics <- first_present(relative_metrics, names(all_change))
if (length(available_relative_metrics) == 0) {
  stop("No relative growth metrics found. Expected columns like d_G_0_20_pct.", call. = FALSE)
}

all_change <- all_change %>%
  mutate(
    id = as.character(id),
    source_label = dplyr::recode(uncertainty_source, !!!source_label_map, .default = uncertainty_source)
  )

source_levels <- c(
  "A. AGB perturbation",
  "A. Alternative AGB product",
  "B. Disturbance year / age",
  "C. Model fitting",
  "D. Field data bias",
  "Combined A-D Monte Carlo"
)
source_levels <- source_levels[source_levels %in% unique(all_change$source_label)]

change_long <- all_change %>%
  select(id, scenario, uncertainty_source, source_label, all_of(available_relative_metrics)) %>%
  pivot_longer(
    cols = all_of(available_relative_metrics),
    names_to = "metric",
    values_to = "rel_change_pct"
  ) %>%
  mutate(
    metric_label = dplyr::recode(metric, !!!metric_label_map, .default = metric),
    source_label = factor(source_label, levels = source_levels),
    metric_label = factor(metric_label, levels = unique(metric_label_map[available_relative_metrics]))
  ) %>%
  filter(is.finite(rel_change_pct))

write_csv(change_long, file.path(table_dir, "uncertainty_relative_change_long.csv"))

# -----------------------------
# 5. NON-SPATIAL FIGURES
# -----------------------------

message_time("Making non-spatial uncertainty figures")

# Figure 1: boxplots of relative change by source.
p1 <- ggplot(change_long, aes(x = source_label, y = rel_change_pct)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, color = "gray40") +
  geom_boxplot(outlier.alpha = 0.06, width = 0.65, linewidth = 0.35) +
  facet_wrap(~ metric_label, scales = "free_y", ncol = 2) +
  labs(
    x = NULL,
    y = "Relative change from baseline (%)",
    title = "Growth-rate uncertainty across sources"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "gray95", color = NA)
  )

save_plot(p1, "Fig1_boxplot_relative_change_by_source.png", width = 11, height = 8)
save_plot(p1, "Fig1_boxplot_relative_change_by_source.pdf", width = 11, height = 8)

# Figure 2: median, IQR, and 95% interval.
summary_change <- change_long %>%
  group_by(source_label, metric, metric_label) %>%
  summarise(
    n = n(),
    median = median(rel_change_pct, na.rm = TRUE),
    mean = mean(rel_change_pct, na.rm = TRUE),
    sd = sd(rel_change_pct, na.rm = TRUE),
    p025 = safe_quantile(rel_change_pct, 0.025),
    p25 = safe_quantile(rel_change_pct, 0.25),
    p75 = safe_quantile(rel_change_pct, 0.75),
    p975 = safe_quantile(rel_change_pct, 0.975),
    median_abs = median(abs(rel_change_pct), na.rm = TRUE),
    .groups = "drop"
  )

write_csv(summary_change, file.path(table_dir, "uncertainty_relative_change_summary_by_source_metric.csv"))

p2 <- ggplot(summary_change, aes(x = median, y = source_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, color = "gray40") +
  geom_segment(aes(x = p025, xend = p975, y = source_label, yend = source_label), linewidth = 0.5) +
  geom_segment(aes(x = p25, xend = p75, y = source_label, yend = source_label), linewidth = 1.4) +
  geom_point(size = 2) +
  facet_wrap(~ metric_label, scales = "free_x", ncol = 2) +
  labs(
    x = "Relative change from baseline (%)",
    y = NULL,
    title = "Median and uncertainty interval of growth-rate changes"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "gray95", color = NA)
  )

save_plot(p2, "Fig2_pointrange_relative_change_summary.png", width = 11, height = 8)
save_plot(p2, "Fig2_pointrange_relative_change_summary.pdf", width = 11, height = 8)

# Figure 3: heatmap of median absolute relative change.
heatmap_df <- summary_change %>%
  select(source_label, metric_label, median_abs)

p3 <- ggplot(heatmap_df, aes(x = metric_label, y = source_label, fill = median_abs)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1f", median_abs)), size = 3) +
  scale_fill_viridis_c(name = "Median |% change|", na.value = "gray90") +
  labs(
    x = NULL,
    y = NULL,
    title = "Magnitude of uncertainty across sources and growth metrics"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

save_plot(p3, "Fig3_heatmap_median_abs_relative_change.png", width = 8.5, height = 5.5)
save_plot(p3, "Fig3_heatmap_median_abs_relative_change.pdf", width = 8.5, height = 5.5)

# Figure 4: Combined Monte Carlo histograms.
combined_change <- combined_change %>%
  mutate(id = as.character(id))

available_combined_relative_metrics <- first_present(available_relative_metrics, names(combined_change))
combined_long <- combined_change %>%
  select(id, scenario, uncertainty_source, all_of(available_combined_relative_metrics)) %>%
  pivot_longer(
    cols = all_of(available_combined_relative_metrics),
    names_to = "metric",
    values_to = "rel_change_pct"
  ) %>%
  mutate(
    metric_label = dplyr::recode(metric, !!!metric_label_map, .default = metric),
    metric_label = factor(metric_label, levels = unique(metric_label_map[available_combined_relative_metrics]))
  ) %>%
  filter(is.finite(rel_change_pct))

p4 <- ggplot(combined_long, aes(x = rel_change_pct)) +
  geom_histogram(bins = 60, fill = "gray60", color = "white", linewidth = 0.15) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, color = "gray30") +
  facet_wrap(~ metric_label, scales = "free", ncol = 2) +
  labs(
    x = "Relative change from baseline (%)",
    y = "Count",
    title = "Combined A-D Monte Carlo uncertainty"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "gray95", color = NA)
  )

save_plot(p4, "Fig4_combined_MC_histograms.png", width = 11, height = 8)
save_plot(p4, "Fig4_combined_MC_histograms.pdf", width = 11, height = 8)

# Figure 5: variance contribution estimated from relative-change distributions.
variance_contribution <- change_long %>%
  group_by(metric, metric_label, source_label) %>%
  summarise(
    variance = var(rel_change_pct, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(metric, metric_label) %>%
  mutate(
    variance_sum = sum(variance, na.rm = TRUE),
    variance_contribution_pct = ifelse(variance_sum > 0, 100 * variance / variance_sum, NA_real_)
  ) %>%
  ungroup()

write_csv(variance_contribution, file.path(table_dir, "uncertainty_variance_contribution_from_relative_changes.csv"))

p5 <- ggplot(variance_contribution, aes(x = metric_label, y = variance_contribution_pct, fill = source_label)) +
  geom_col(width = 0.75) +
  labs(
    x = NULL,
    y = "Variance contribution (%)",
    fill = "Uncertainty source",
    title = "Relative contribution of uncertainty sources"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

save_plot(p5, "Fig5_variance_contribution.png", width = 9.5, height = 6)
save_plot(p5, "Fig5_variance_contribution.pdf", width = 9.5, height = 6)

# -----------------------------
# 6. SPATIAL UNCERTAINTY TABLES AND MAPS
# -----------------------------

message_time("Preparing spatial uncertainty summaries")

baseline_valid <- baseline_valid %>% mutate(id = as.character(id))
combined_valid <- combined_valid %>% mutate(id = as.character(id))

available_abs_metrics <- first_present(growth_metrics, names(combined_valid))
if (length(available_abs_metrics) == 0) {
  stop("combined_valid does not contain growth metrics such as G_0_20, G_20_100, or G_peak.", call. = FALSE)
}

# Absolute combined-MC uncertainty by 1-degree grid cell.
combined_spatial_abs <- combined_valid %>%
  group_by(id) %>%
  summarise(
    n_mc_valid = n(),
    across(
      all_of(available_abs_metrics),
      list(
        mean = ~ mean(.x, na.rm = TRUE),
        median = ~ median(.x, na.rm = TRUE),
        sd = ~ safe_sd(.x),
        cv = ~ safe_cv(.x),
        p025 = ~ safe_quantile(.x, 0.025),
        p975 = ~ safe_quantile(.x, 0.975),
        i95 = ~ safe_quantile(.x, 0.975) - safe_quantile(.x, 0.025)
      ),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )

# Relative combined-MC uncertainty by 1-degree grid cell.
available_combined_relative_metrics <- first_present(relative_metrics, names(combined_change))
combined_spatial_rel <- combined_change %>%
  mutate(id = as.character(id)) %>%
  group_by(id) %>%
  summarise(
    n_mc_change = n(),
    across(
      all_of(available_combined_relative_metrics),
      list(
        median = ~ median(.x, na.rm = TRUE),
        mean = ~ mean(.x, na.rm = TRUE),
        sd = ~ safe_sd(.x),
        p025 = ~ safe_quantile(.x, 0.025),
        p975 = ~ safe_quantile(.x, 0.975),
        i95 = ~ safe_quantile(.x, 0.975) - safe_quantile(.x, 0.025),
        abs_median = ~ median(abs(.x), na.rm = TRUE)
      ),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )

baseline_spatial <- baseline_valid %>%
  select(id, any_of(available_abs_metrics)) %>%
  rename_with(~ paste0(.x, "_baseline"), -id)

spatial_uncertainty_summary <- baseline_spatial %>%
  full_join(combined_spatial_abs, by = "id") %>%
  full_join(combined_spatial_rel, by = "id")

write_csv(spatial_uncertainty_summary, file.path(table_dir, "combined_A_D_spatial_uncertainty_by_1d_grid.csv"))
message_time("Saved spatial uncertainty table: ", file.path(table_dir, "combined_A_D_spatial_uncertainty_by_1d_grid.csv"))

# Load grid and make maps if path_grid is supplied.
if (isTRUE(make_spatial_maps) && !is.na(path_grid) && file.exists(path_grid)) {

  message_time("Reading spatial grid: ", path_grid)

  grid_1d <- sf::st_read(path_grid, quiet = TRUE)

  if (!grid_id_col %in% names(grid_1d)) {
    stop(
      "grid_id_col = '", grid_id_col, "' was not found in the spatial grid. Available columns are:\n",
      paste(names(grid_1d), collapse = ", "),
      call. = FALSE
    )
  }

  grid_1d <- grid_1d %>%
    mutate(id = as.character(.data[[grid_id_col]]))

  map_df <- grid_1d %>%
    left_join(spatial_uncertainty_summary, by = "id")

  # Save spatial table for GIS.
  spatial_gpkg <- file.path(table_dir, "combined_A_D_spatial_uncertainty_1d_grid.gpkg")
  suppressWarnings(sf::st_write(map_df, spatial_gpkg, delete_dsn = TRUE, quiet = TRUE))
  message_time("Saved spatial uncertainty GeoPackage: ", spatial_gpkg)

  make_uncertainty_map <- function(var_name, title, fill_label, filename, cap_q = map_cap_quantile) {
    if (!var_name %in% names(map_df)) {
      message_time("Skipping map. Column not found: ", var_name)
      return(invisible(NULL))
    }

    x <- map_df[[var_name]]
    lims <- cap_upper(x, q = cap_q)

    p <- ggplot(map_df) +
      geom_sf(aes(fill = .data[[var_name]]), color = NA) +
      scale_fill_viridis_c(
        name = fill_label,
        na.value = "gray90",
        limits = lims,
        oob = scales::squish
      ) +
      coord_sf(expand = FALSE) +
      labs(title = title) +
      theme_bw(base_size = 12) +
      theme(
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank(),
        plot.title = element_text(size = 12),
        legend.position = "right"
      )

    save_plot(p, paste0(filename, ".png"), width = 12, height = 6)
    save_plot(p, paste0(filename, ".pdf"), width = 12, height = 6)
    invisible(p)
  }

  # CV maps for absolute growth-rate uncertainty.
  for (metric in available_abs_metrics) {
    metric_label <- dplyr::recode(metric, !!!metric_label_map_abs, .default = metric)

    make_uncertainty_map(
      var_name = paste0(metric, "_cv"),
      title = paste0("Combined A-D uncertainty: CV of ", metric_label, " growth rate"),
      fill_label = "CV (%)",
      filename = paste0("Map_combined_A_D_CV_", metric)
    )

    make_uncertainty_map(
      var_name = paste0(metric, "_i95"),
      title = paste0("Combined A-D uncertainty: 95% interval width of ", metric_label, " growth rate"),
      fill_label = "95% interval width",
      filename = paste0("Map_combined_A_D_I95_width_", metric)
    )

    make_uncertainty_map(
      var_name = paste0("d_", metric, "_pct_i95"),
      title = paste0("Combined A-D uncertainty: relative 95% interval width of ", metric_label),
      fill_label = "Relative 95% width (%)",
      filename = paste0("Map_combined_A_D_relative_I95_width_", metric)
    )
  }

  # Baseline maps for context.
  for (metric in available_abs_metrics) {
    metric_label <- dplyr::recode(metric, !!!metric_label_map_abs, .default = metric)

    make_uncertainty_map(
      var_name = paste0(metric, "_baseline"),
      title = paste0("Baseline ", metric_label, " growth rate"),
      fill_label = "Mg C ha^-1 yr^-1",
      filename = paste0("Map_baseline_", metric)
    )
  }

} else {
  message_time(
    "Spatial maps skipped. To make maps, set path_grid to a valid spatial grid file and make_spatial_maps = TRUE."
  )
}

# -----------------------------
# 7. KEY NUMERIC TABLE FOR MANUSCRIPT
# -----------------------------

combined_summary_for_text <- combined_long %>%
  group_by(metric, metric_label) %>%
  summarise(
    n = n(),
    median_rel_change_pct = median(rel_change_pct, na.rm = TRUE),
    mean_rel_change_pct = mean(rel_change_pct, na.rm = TRUE),
    p025_rel_change_pct = safe_quantile(rel_change_pct, 0.025),
    p975_rel_change_pct = safe_quantile(rel_change_pct, 0.975),
    median_abs_rel_change_pct = median(abs(rel_change_pct), na.rm = TRUE),
    .groups = "drop"
  )

write_csv(combined_summary_for_text, file.path(table_dir, "combined_A_D_summary_for_manuscript_text.csv"))

message_time("All uncertainty figures and tables completed.")
message_time("Figures saved to: ", fig_dir)
message_time("Tables saved to: ", table_dir)
