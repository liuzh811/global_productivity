# ============================================================
# Plot uncertainty figures for 1-degree Chapman-Richards growth-curve analysis
# Sources: AGB uncertainty, disturbance-year/age uncertainty,
#          model-fitting uncertainty, field-data bias, and combined A-D MC.
#
# Author: generated for growth-curve uncertainty revision
# Last updated: 2026-05-21
# ============================================================

# -----------------------------
# 0. USER SETTINGS
# -----------------------------

# Folder containing outputs from cr_growth_uncertainty_A_D_v5_fast_serial.R
out_dir <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d/results_uncertainty_A_D"

# Optional: 1-degree grid shapefile or geopackage used for spatial maps.
# Leave as NA_character_ if you only want non-spatial plots.
# Example:
# path_grid <- "E:/Ctrees_work/Regrowth/regrowth_curve/data_20240501_1d/grid_1d.shp"
path_grid <- NA_character_

# Name of grid-cell ID column in the grid spatial file.
grid_id_col <- "id"

# Output folder for figures and summary tables.
fig_dir <- file.path(out_dir, "figures_uncertainty")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Figure export settings.
fig_dpi <- 300
save_pdf <- TRUE
save_png <- TRUE

# Whether to use 100-200 or 100-300 as the main old-forest metric.
# Options: "G_100_200" or "G_100_300".
old_growth_metric <- "G_100_200"

# Optional axis clipping for boxplots and histograms.
# Use NULL to avoid clipping.
relative_change_clip <- c(-100, 100)

# -----------------------------
# 1. LIBRARIES
# -----------------------------

required_pkgs <- c(
  "dplyr", "tidyr", "ggplot2", "readr", "stringr",
  "forcats", "scales", "sf", "tibble", "purrr"
)

install_missing <- FALSE

missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  msg <- paste0(
    "Missing required packages: ", paste(missing_pkgs, collapse = ", "),
    "\nInstall them with install.packages(c('", paste(missing_pkgs, collapse = "','"), "'))"
  )
  if (isTRUE(install_missing)) {
    install.packages(missing_pkgs)
  } else {
    stop(msg, call. = FALSE)
  }
}

library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(stringr)
library(forcats)
library(scales)
library(sf)
library(tibble)
library(purrr)

# -----------------------------
# 2. HELPER FUNCTIONS
# -----------------------------

message_time <- function(...) {
  message(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
}

safe_read_csv <- function(path, required = FALSE) {
  if (!file.exists(path)) {
    if (isTRUE(required)) {
      stop("Required file not found: ", path, call. = FALSE)
    }
    warning("File not found, returning empty tibble: ", path)
    return(tibble())
  }
  readr::read_csv(path, show_col_types = FALSE) %>% as_tibble()
}

save_plot <- function(plot, filename_base, width, height, dpi = fig_dpi) {
  if (isTRUE(save_png)) {
    ggsave(
      filename = file.path(fig_dir, paste0(filename_base, ".png")),
      plot = plot,
      width = width,
      height = height,
      dpi = dpi
    )
  }
  if (isTRUE(save_pdf)) {
    ggsave(
      filename = file.path(fig_dir, paste0(filename_base, ".pdf")),
      plot = plot,
      width = width,
      height = height
    )
  }
  invisible(plot)
}

check_cols <- function(df, cols, df_name = deparse(substitute(df))) {
  missing_cols <- setdiff(cols, names(df))
  if (length(missing_cols) > 0) {
    stop(
      df_name, " is missing required columns: ", paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

clean_source_labels <- function(x) {
  dplyr::recode(
    x,
    "AGB_scalar" = "A. AGB uncertainty",
    "A_AGB_scalar" = "A. AGB uncertainty",
    "B_age_shift" = "B. Disturbance year / age",
    "C_model_fitting" = "C. Model fitting",
    "D_field_subsample" = "D. Field data bias",
    "combined_A_D_MC" = "Combined A-D Monte Carlo",
    .default = x
  )
}

metric_labels <- c(
  "d_G_0_20_pct" = "0-20 years",
  "d_G_20_100_pct" = "20-100 years",
  "d_G_100_200_pct" = "100-200 years",
  "d_G_100_300_pct" = "100-300 years",
  "d_G_peak_pct" = "Peak growth"
)

absolute_metric_labels <- c(
  "G_0_20" = "0-20 years",
  "G_20_100" = "20-100 years",
  "G_100_200" = "100-200 years",
  "G_100_300" = "100-300 years",
  "G_peak" = "Peak growth"
)

source_levels <- c(
  "A. AGB uncertainty",
  "B. Disturbance year / age",
  "C. Model fitting",
  "D. Field data bias",
  "Combined A-D Monte Carlo"
)

# -----------------------------
# 3. LOAD UNCERTAINTY OUTPUTS
# -----------------------------

message_time("Loading uncertainty outputs from: ", out_dir)

baseline_valid <- safe_read_csv(file.path(out_dir, "baseline_curve_param_valid.csv"), required = TRUE)

A_scalar_change <- safe_read_csv(file.path(out_dir, "A_AGB_scalar_relative_change_vs_baseline.csv"))
B_age_change    <- safe_read_csv(file.path(out_dir, "B_age_shift_relative_change_vs_baseline.csv"))
C_fit_change    <- safe_read_csv(file.path(out_dir, "C_model_fitting_relative_change_vs_baseline.csv"))
D_field_change  <- safe_read_csv(file.path(out_dir, "D_field_subsample_relative_change_vs_baseline.csv"))
combined_change <- safe_read_csv(file.path(out_dir, "combined_A_D_MC_relative_change_vs_baseline.csv"))

A_scalar_valid <- safe_read_csv(file.path(out_dir, "A_AGB_scalar_valid.csv"))
B_age_valid    <- safe_read_csv(file.path(out_dir, "B_age_shift_valid.csv"))
C_fit_valid    <- safe_read_csv(file.path(out_dir, "C_model_fitting_valid.csv"))
D_field_valid  <- safe_read_csv(file.path(out_dir, "D_field_subsample_valid.csv"))
combined_valid <- safe_read_csv(file.path(out_dir, "combined_A_D_MC_valid.csv"), required = TRUE)

# #Optional alternative AGB product files if you generated them.
# A_product_change <- safe_read_csv(file.path(out_dir, "A_AGB_product_relative_change_vs_baseline.csv"))
# A_product_valid  <- safe_read_csv(file.path(out_dir, "A_AGB_product_valid.csv"))
if (!exists("A_product_change")) A_product_change <- tibble()
if (!exists("A_product_valid")) A_product_valid <- tibble()
# Combine relative-change data.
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

# Select available relative-change metrics.
metric_cols_all <- intersect(names(metric_labels), names(all_change))
if (length(metric_cols_all) == 0) {
  stop("No d_G_*_pct columns found in all_change.", call. = FALSE)
}

# Keep preferred old-growth metric if both exist.
if (old_growth_metric == "G_100_200") {
  metric_cols_plot <- setdiff(metric_cols_all, "d_G_100_300_pct")
} else if (old_growth_metric == "G_100_300") {
  metric_cols_plot <- setdiff(metric_cols_all, "d_G_100_200_pct")
} else {
  metric_cols_plot <- metric_cols_all
}

change_long <- all_change %>%
  mutate(
    id = as.character(id),
    source_label = clean_source_labels(uncertainty_source)
  ) %>%
  select(id, scenario, uncertainty_source, source_label, all_of(metric_cols_plot)) %>%
  pivot_longer(
    cols = all_of(metric_cols_plot),
    names_to = "metric",
    values_to = "rel_change_pct"
  ) %>%
  mutate(
    rel_change_pct = as.numeric(rel_change_pct),
    metric_label = dplyr::recode(metric, !!!metric_labels),
    source_label = factor(source_label, levels = source_levels),
    metric_label = factor(metric_label, levels = unname(metric_labels[metric_cols_plot]))
  ) %>%
  filter(is.finite(rel_change_pct))

# Optional clipped version for visual readability.
change_long_for_box <- change_long
if (!is.null(relative_change_clip) && length(relative_change_clip) == 2) {
  change_long_for_box <- change_long_for_box %>%
    mutate(
      rel_change_pct_plot = pmax(relative_change_clip[1], pmin(relative_change_clip[2], rel_change_pct)),
      clipped = rel_change_pct < relative_change_clip[1] | rel_change_pct > relative_change_clip[2]
    )
} else {
  change_long_for_box <- change_long_for_box %>%
    mutate(rel_change_pct_plot = rel_change_pct, clipped = FALSE)
}

message_time("Loaded ", nrow(change_long), " relative-change records for plotting.")

# -----------------------------
# 4. SUMMARY TABLES
# -----------------------------

summary_change <- change_long %>%
  group_by(source_label, metric, metric_label) %>%
  summarise(
    n = sum(is.finite(rel_change_pct)),
    mean = mean(rel_change_pct, na.rm = TRUE),
    median = median(rel_change_pct, na.rm = TRUE),
    sd = sd(rel_change_pct, na.rm = TRUE),
    p025 = quantile(rel_change_pct, 0.025, na.rm = TRUE),
    p25 = quantile(rel_change_pct, 0.25, na.rm = TRUE),
    p75 = quantile(rel_change_pct, 0.75, na.rm = TRUE),
    p975 = quantile(rel_change_pct, 0.975, na.rm = TRUE),
    median_abs_change = median(abs(rel_change_pct), na.rm = TRUE),
    .groups = "drop"
  )

write_csv(summary_change, file.path(fig_dir, "summary_relative_change_by_source_metric.csv"))

# Combined MC absolute uncertainty summary by grid cell and metric.
abs_metric_cols <- intersect(names(absolute_metric_labels), names(combined_valid))
if (length(abs_metric_cols) > 0) {
  combined_abs_long <- combined_valid %>%
    mutate(id = as.character(id)) %>%
    select(id, scenario, all_of(abs_metric_cols)) %>%
    pivot_longer(
      cols = all_of(abs_metric_cols),
      names_to = "metric",
      values_to = "value"
    ) %>%
    mutate(
      value = as.numeric(value),
      metric_label = dplyr::recode(metric, !!!absolute_metric_labels)
    ) %>%
    filter(is.finite(value))

  combined_abs_summary <- combined_abs_long %>%
    group_by(metric, metric_label) %>%
    summarise(
      n = n(),
      mean = mean(value, na.rm = TRUE),
      median = median(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      p025 = quantile(value, 0.025, na.rm = TRUE),
      p25 = quantile(value, 0.25, na.rm = TRUE),
      p75 = quantile(value, 0.75, na.rm = TRUE),
      p975 = quantile(value, 0.975, na.rm = TRUE),
      .groups = "drop"
    )

  write_csv(combined_abs_summary, file.path(fig_dir, "summary_combined_MC_absolute_growth_metrics.csv"))
}

# -----------------------------
# 5. FIGURE 1: BOXPLOTS OF RELATIVE CHANGE BY SOURCE
# -----------------------------

message_time("Creating Figure 1: boxplots of relative change by source")

p1 <- ggplot(change_long_for_box, aes(x = source_label, y = rel_change_pct_plot)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, color = "gray40") +
  geom_boxplot(outlier.alpha = 0.08, width = 0.7, na.rm = TRUE) +
  facet_wrap(~ metric_label, scales = "free_y", ncol = 2) +
  labs(
    x = NULL,
    y = if (!is.null(relative_change_clip)) {
      paste0("Relative change from baseline (%), clipped to [", relative_change_clip[1], ", ", relative_change_clip[2], "]")
    } else {
      "Relative change from baseline (%)"
    },
    title = "Growth-rate uncertainty across sources"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "gray95")
  )

save_plot(p1, "Fig1_boxplot_relative_change_by_source", width = 10, height = 8)


# -----------------------------
# 6. FIGURE 2: POINT-RANGE SUMMARY
# -----------------------------

message_time("Creating Figure 2: point-range summary")

p2 <- ggplot(summary_change, aes(x = median, y = source_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, color = "gray40") +
  geom_errorbarh(aes(xmin = p025, xmax = p975), height = 0.15, linewidth = 0.5) +
  geom_errorbarh(aes(xmin = p25, xmax = p75), height = 0.35, linewidth = 1.2) +
  geom_point(size = 2) +
  facet_wrap(~ metric_label, scales = "free_x", ncol = 2) +
  labs(
    x = "Relative change from baseline (%)",
    y = NULL,
    title = "Median and uncertainty intervals of growth-rate changes",
    caption = "Thick bars show interquartile ranges; thin bars show 2.5th-97.5th percentile intervals."
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "gray95")
  )

save_plot(p2, "Fig2_pointrange_relative_change_summary", width = 10, height = 8)

# -----------------------------
# 7. FIGURE 3: HEATMAP OF MEDIAN ABSOLUTE RELATIVE CHANGE
# -----------------------------

message_time("Creating Figure 3: heatmap of median absolute relative change")

heatmap_df <- summary_change %>%
  select(source_label, metric_label, median_abs_change)

p3 <- ggplot(heatmap_df, aes(x = metric_label, y = source_label, fill = median_abs_change)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.1f", median_abs_change)), size = 3) +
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

save_plot(p3, "Fig3_heatmap_median_abs_relative_change", width = 8.5, height = 5)

# -----------------------------
# 8. FIGURE 4: COMBINED MC HISTOGRAMS
# -----------------------------

message_time("Creating Figure 4: combined Monte Carlo histograms")

combined_metric_cols <- intersect(metric_cols_plot, names(combined_change))
combined_long <- combined_change %>%
  mutate(id = as.character(id)) %>%
  select(id, scenario, uncertainty_source, all_of(combined_metric_cols)) %>%
  pivot_longer(
    cols = all_of(combined_metric_cols),
    names_to = "metric",
    values_to = "rel_change_pct"
  ) %>%
  mutate(
    rel_change_pct = as.numeric(rel_change_pct),
    metric_label = dplyr::recode(metric, !!!metric_labels),
    metric_label = factor(metric_label, levels = unname(metric_labels[combined_metric_cols]))
  ) %>%
  filter(is.finite(rel_change_pct))

combined_long_for_hist <- combined_long
if (!is.null(relative_change_clip) && length(relative_change_clip) == 2) {
  combined_long_for_hist <- combined_long_for_hist %>%
    filter(rel_change_pct >= relative_change_clip[1], rel_change_pct <= relative_change_clip[2])
}

p4 <- ggplot(combined_long_for_hist, aes(x = rel_change_pct)) +
  geom_histogram(bins = 50, fill = "gray60", color = "white") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, color = "gray40") +
  facet_wrap(~ metric_label, scales = "free", ncol = 2) +
  labs(
    x = "Relative change from baseline (%)",
    y = "Count",
    title = "Combined A-D Monte Carlo uncertainty"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "gray95")
  )

save_plot(p4, "Fig4_combined_MC_histograms", width = 10, height = 8)

# -----------------------------
# 9. FIGURE 5: COMBINED MC GRID-LEVEL UNCERTAINTY SUMMARY
# -----------------------------

message_time("Creating Figure 5: grid-level combined uncertainty boxplots")

if (length(abs_metric_cols) > 0) {
  combined_grid_summary_long <- combined_abs_long %>%
    group_by(id, metric, metric_label) %>%
    summarise(
      mean_value = mean(value, na.rm = TRUE),
      sd_value = sd(value, na.rm = TRUE),
      p025 = quantile(value, 0.025, na.rm = TRUE),
      p975 = quantile(value, 0.975, na.rm = TRUE),
      i95 = p975 - p025,
      cv = ifelse(abs(mean_value) > 0, 100 * sd_value / abs(mean_value), NA_real_),
      .groups = "drop"
    ) %>%
    filter(is.finite(cv)) %>%
    mutate(
      metric_label = factor(metric_label, levels = unname(absolute_metric_labels[abs_metric_cols]))
    )

  write_csv(combined_grid_summary_long, file.path(fig_dir, "combined_MC_grid_level_uncertainty_summary.csv"))

  p5 <- ggplot(combined_grid_summary_long, aes(x = metric_label, y = cv)) +
    geom_boxplot(outlier.alpha = 0.08, width = 0.7, na.rm = TRUE) +
    labs(
      x = NULL,
      y = "Grid-cell coefficient of variation (%)",
      title = "Grid-level combined uncertainty across growth metrics"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      panel.grid.minor = element_blank()
    )

  save_plot(p5, "Fig5_grid_level_combined_uncertainty_CV_boxplot", width = 8, height = 5)
}

# -----------------------------
# 10. FIGURE 6: VARIANCE CONTRIBUTION
# -----------------------------

message_time("Creating Figure 6: variance contribution")

# Prefer existing file if available; otherwise compute from all_change.
variance_file <- file.path(out_dir, "uncertainty_A_D_variance_contribution.csv")

if (file.exists(variance_file)) {
  variance_raw <- safe_read_csv(variance_file)

  # Flexible handling: either already long or wide.
  if (all(c("metric", "uncertainty_source", "variance_contribution_pct") %in% names(variance_raw))) {
    variance_long <- variance_raw %>%
      mutate(
        source_label = clean_source_labels(uncertainty_source),
        metric_label = dplyr::recode(metric, !!!metric_labels)
      )
  } else if ("metric" %in% names(variance_raw)) {
    variance_long <- variance_raw %>%
      pivot_longer(
        cols = -metric,
        names_to = "uncertainty_source",
        values_to = "variance_contribution_pct"
      ) %>%
      mutate(
        source_label = clean_source_labels(uncertainty_source),
        metric_label = dplyr::recode(metric, !!!metric_labels)
      )
  } else {
    warning("Variance contribution file has unrecognized format. Computing variance contribution from all_change instead.")
    variance_long <- NULL
  }
} else {
  variance_long <- NULL
}

if (is.null(variance_long)) {
  variance_long <- change_long %>%
    filter(source_label != "Combined A-D Monte Carlo") %>%
    group_by(metric, metric_label, uncertainty_source, source_label) %>%
    summarise(var_value = var(rel_change_pct, na.rm = TRUE), .groups = "drop") %>%
    group_by(metric, metric_label) %>%
    mutate(
      total_var = sum(var_value, na.rm = TRUE),
      variance_contribution_pct = ifelse(total_var > 0, 100 * var_value / total_var, NA_real_)
    ) %>%
    ungroup()
}

variance_long <- variance_long %>%
  mutate(
    source_label = factor(source_label, levels = source_levels),
    metric_label = factor(metric_label, levels = unname(metric_labels[metric_cols_plot])),
    variance_contribution_pct = as.numeric(variance_contribution_pct)
  ) %>%
  filter(is.finite(variance_contribution_pct), !is.na(source_label), !is.na(metric_label))

write_csv(variance_long, file.path(fig_dir, "variance_contribution_for_plot.csv"))

if (nrow(variance_long) > 0) {
  p6 <- ggplot(variance_long, aes(x = metric_label, y = variance_contribution_pct, fill = source_label)) +
    geom_col(position = "stack") +
    labs(
      x = NULL,
      y = "Variance contribution (%)",
      fill = "Uncertainty source",
      title = "Relative contribution of each uncertainty source"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    )

  save_plot(p6, "Fig6_variance_contribution", width = 9, height = 6)
}

# -----------------------------
# 11. FIGURE 7-9: SPATIAL MAPS OF COMBINED UNCERTAINTY
# -----------------------------

message_time("Checking whether spatial maps can be created")

can_map <- !is.na(path_grid) && file.exists(path_grid) && length(abs_metric_cols) > 0

if (isTRUE(can_map)) {
  message_time("Reading grid spatial file: ", path_grid)

  grid_1d <- sf::st_read(path_grid, quiet = TRUE)

  if (!grid_id_col %in% names(grid_1d)) {
    stop("grid_id_col not found in grid file: ", grid_id_col, call. = FALSE)
  }

  grid_1d <- grid_1d %>%
    mutate(id = as.character(.data[[grid_id_col]]))

  combined_spatial_summary <- combined_grid_summary_long %>%
    select(id, metric, metric_label, mean_value, sd_value, cv, i95) %>%
    pivot_wider(
      id_cols = id,
      names_from = metric,
      values_from = c(mean_value, sd_value, cv, i95),
      names_glue = "{metric}_{.value}"
    )

  map_df <- grid_1d %>%
    left_join(combined_spatial_summary, by = "id")

  plot_uncertainty_map <- function(metric_base, metric_title, variable = "cv") {
    value_col <- paste0(metric_base, "_", variable)

    if (!value_col %in% names(map_df)) {
      warning("Map variable not found: ", value_col)
      return(NULL)
    }

    legend_name <- if (variable == "cv") "CV (%)" else "95% interval width"

    p <- ggplot(map_df) +
      geom_sf(aes(fill = .data[[value_col]]), color = NA) +
      scale_fill_viridis_c(name = legend_name, na.value = "gray90") +
      labs(title = paste0("Combined uncertainty in ", metric_title)) +
      theme_bw(base_size = 12) +
      theme(
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank()
      )

    filename <- paste0("Fig_map_combined_uncertainty_", metric_base, "_", variable)
    save_plot(p, filename, width = 12, height = 6)
    p
  }

  # Create maps for important metrics if available.
  if ("G_0_20" %in% abs_metric_cols) {
    p_map_0_20 <- plot_uncertainty_map("G_0_20", "0-20 year growth rate", variable = "cv")
  }

  if ("G_20_100" %in% abs_metric_cols) {
    p_map_20_100 <- plot_uncertainty_map("G_20_100", "20-100 year growth rate", variable = "cv")
  }

  if ("G_peak" %in% abs_metric_cols) {
    p_map_peak <- plot_uncertainty_map("G_peak", "peak growth rate", variable = "cv")
  }

} else {
  message_time(
    "Spatial maps skipped. To enable maps, set path_grid to a valid grid shapefile/geopackage path."
  )
}

# -----------------------------
# 12. OPTIONAL: SCENARIO-SPECIFIC PLOTS FOR A AND B
# -----------------------------

message_time("Creating optional scenario-specific plots for AGB and age perturbation")

# AGB scalar perturbation plot.
if (nrow(A_scalar_change) > 0 && "scenario" %in% names(A_scalar_change)) {
  A_long <- A_scalar_change %>%
    select(id, scenario, uncertainty_source, any_of(metric_cols_plot)) %>%
    pivot_longer(cols = all_of(intersect(metric_cols_plot, names(.))), names_to = "metric", values_to = "rel_change_pct") %>%
    mutate(
      rel_change_pct = as.numeric(rel_change_pct),
      metric_label = dplyr::recode(metric, !!!metric_labels),
      scenario = factor(scenario, levels = unique(sort(scenario)))
    ) %>%
    filter(is.finite(rel_change_pct))

  pA <- ggplot(A_long, aes(x = scenario, y = rel_change_pct)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, color = "gray40") +
    geom_boxplot(outlier.alpha = 0.08, width = 0.7) +
    facet_wrap(~ metric_label, scales = "free_y", ncol = 2) +
    labs(
      x = "AGB perturbation scenario",
      y = "Relative change from baseline (%)",
      title = "Sensitivity of growth rates to AGB perturbation"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      panel.grid.minor = element_blank()
    )

  save_plot(pA, "FigS_A_AGB_scalar_scenario_boxplots", width = 10, height = 8)
}

# Age-shift scenario plot.
if (nrow(B_age_change) > 0 && "scenario" %in% names(B_age_change)) {
  B_long <- B_age_change %>%
    select(id, scenario, uncertainty_source, any_of(metric_cols_plot)) %>%
    pivot_longer(cols = all_of(intersect(metric_cols_plot, names(.))), names_to = "metric", values_to = "rel_change_pct") %>%
    mutate(
      rel_change_pct = as.numeric(rel_change_pct),
      metric_label = dplyr::recode(metric, !!!metric_labels),
      scenario = factor(scenario, levels = unique(sort(scenario)))
    ) %>%
    filter(is.finite(rel_change_pct))

  pB <- ggplot(B_long, aes(x = scenario, y = rel_change_pct)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, color = "gray40") +
    geom_boxplot(outlier.alpha = 0.08, width = 0.7) +
    facet_wrap(~ metric_label, scales = "free_y", ncol = 2) +
    labs(
      x = "Age-shift scenario",
      y = "Relative change from baseline (%)",
      title = "Sensitivity of growth rates to disturbance-year uncertainty"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      panel.grid.minor = element_blank()
    )

  save_plot(pB, "FigS_B_age_shift_scenario_boxplots", width = 10, height = 8)
}

# -----------------------------
# 13. TEXT SUMMARY FOR MANUSCRIPT NOTES
# -----------------------------

message_time("Writing text summary")

text_summary <- summary_change %>%
  arrange(metric_label, desc(median_abs_change)) %>%
  group_by(metric_label) %>%
  slice_head(n = 5) %>%
  ungroup() %>%
  mutate(
    summary_sentence = paste0(
      as.character(metric_label), ": ", as.character(source_label),
      " median change = ", sprintf("%.2f", median),
      "% (95% interval: ", sprintf("%.2f", p025), ", ", sprintf("%.2f", p975), "%)."
    )
  ) %>%
  select(metric_label, source_label, median, p025, p975, median_abs_change, summary_sentence)

write_csv(text_summary, file.path(fig_dir, "manuscript_uncertainty_summary_notes.csv"))

# -----------------------------
# 14. DONE
# -----------------------------

message_time("All uncertainty figures and tables saved to: ", fig_dir)
message_time("Key outputs:")
message_time("  Fig1_boxplot_relative_change_by_source")
message_time("  Fig2_pointrange_relative_change_summary")
message_time("  Fig3_heatmap_median_abs_relative_change")
message_time("  Fig4_combined_MC_histograms")
message_time("  Fig5_grid_level_combined_uncertainty_CV_boxplot")
message_time("  Fig6_variance_contribution")
message_time("  summary_relative_change_by_source_metric.csv")
message_time("  manuscript_uncertainty_summary_notes.csv")

