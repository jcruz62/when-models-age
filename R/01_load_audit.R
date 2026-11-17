# =============================================================================
# 01_load_audit.R  (Phase 1: understand the data)
#
# Answers the three "start here" questions from the project reference:
#   1. How many measurements are in each batch?
#   2. How do the gas proportions change across batches?
#   3. How do concentrations differ over time?
#
# Input : data/raw/.../batch1.dat ... batch10.dat
# Output: data/processed/gas_sensor.rds          (clean data for later scripts)
#         outputs/tables/01_*.csv                 (Table 1 material)
#         outputs/figures/01_gas_composition.png  (Figure 1)
#         outputs/figures/01_concentration.png
# =============================================================================

source(file = here::here("R", "00_setup.R"))


# ---- 1. Find and read the 10 batch files ------------------------------------
# list.files() searches data/raw (and subfolders, recursive = TRUE) for files
# named batch<number>.dat, so it works whether or not you unzipped into a
# "Dataset" subfolder.

batch_files <- list.files(path = path_raw_data,
                          pattern = "^batch[0-9]+\\.dat$",
                          recursive = TRUE,
                          full.names = TRUE)

if (length(batch_files) != 10) {
  stop("Expected 10 batch files in data/raw, found ", length(batch_files),
       ". See data/raw/README.md for download steps.")
}

batch_list <- list()
for (b in 1:10) {
  # Pick the file whose name is exactly batch<b>.dat
  file_b <- batch_files[basename(batch_files) == paste0("batch", b, ".dat")]
  batch_list[[b]] <- read_batch_file(file_path = file_b, batch_number = b)
  cat("Read batch", b, ": n =", nrow(batch_list[[b]]), "\n")
}

# do.call(rbind, list) stacks all 10 data frames into one.
gas_data <- do.call(what = rbind, args = batch_list)

# Attach month information so plots can use real time.
gas_data <- dplyr::left_join(x = gas_data,
                             y = BATCH_INFO[, c("batch", "month_mid")],
                             by = "batch")

cat("\nTotal rows:", nrow(gas_data), "(expected 13,910)\n")


# ---- 2. Basic checks: missing values, duplicates, ranges ---------------------

n_missing <- sum(is.na(gas_data[, FEATURE_NAMES]))
cat("Missing feature values:", n_missing, "\n")

n_duplicate_rows <- sum(duplicated(gas_data[, c("gas_code", "concentration",
                                                 FEATURE_NAMES)]))
cat("Exact duplicate rows:", n_duplicate_rows, "\n")

feature_ranges <- data.frame(
  feature = FEATURE_NAMES,
  min     = apply(X = gas_data[, FEATURE_NAMES], MARGIN = 2, FUN = min),
  median  = apply(X = gas_data[, FEATURE_NAMES], MARGIN = 2, FUN = median),
  max     = apply(X = gas_data[, FEATURE_NAMES], MARGIN = 2, FUN = max)
)
readr::write_csv(x = feature_ranges,
                 file = file.path(path_tables, "01_feature_ranges.csv"))


# ---- 3. Q1: counts per batch vs UCI documentation ---------------------------

batch_counts <- gas_data |>
  dplyr::count(batch, name = "n_observed") |>
  dplyr::left_join(y = BATCH_INFO, by = "batch") |>
  dplyr::mutate(matches_documented = n_observed == documented_n)

print(batch_counts)
readr::write_csv(x = batch_counts,
                 file = file.path(path_tables, "01_batch_counts.csv"))


# ---- 4. Q2: gas composition by batch ----------------------------------------
# .drop = FALSE keeps gases with 0 rows in a batch (e.g. toluene in 3-5),
# so the zeros show up in the table instead of silently disappearing.

gas_by_batch <- gas_data |>
  dplyr::count(batch, gas, name = "n", .drop = FALSE) |>
  dplyr::group_by(batch) |>
  dplyr::mutate(proportion = n / sum(n)) |>
  dplyr::ungroup()

# Wide version: one row per batch, one column per gas (easier to read).
gas_by_batch_wide <- tidyr::pivot_wider(data = gas_by_batch,
                                        id_cols = batch,
                                        names_from = gas,
                                        values_from = n)
print(gas_by_batch_wide)
readr::write_csv(x = gas_by_batch_wide,
                 file = file.path(path_tables, "01_gas_by_batch_counts.csv"))

figure_composition <- ggplot2::ggplot(
  data = gas_by_batch,
  mapping = ggplot2::aes(x = factor(batch), y = proportion, fill = gas)
) +
  ggplot2::geom_col(width = 0.8) +
  ggplot2::labs(
    title = "Gas mix changes from batch to batch (label shift)",
    x = "Batch (in time order; not evenly spaced)",
    y = "Proportion of measurements",
    fill = "Gas"
  ) +
  ggplot2::theme_minimal()

ggplot2::ggsave(filename = file.path(path_figures, "01_gas_composition.png"),
                plot = figure_composition, width = 8, height = 4.5, dpi = 150)


# ---- 5. Q3: concentration by gas and batch ----------------------------------
# A feature shift can come from different concentrations, not sensor aging.
# This table is how we check for that confounder.

concentration_summary <- gas_data |>
  dplyr::group_by(gas, batch) |>
  dplyr::summarise(n = dplyr::n(),
                   median_ppmv = median(concentration),
                   min_ppmv = min(concentration),
                   max_ppmv = max(concentration),
                   .groups = "drop")

readr::write_csv(x = concentration_summary,
                 file = file.path(path_tables, "01_concentration_by_gas_batch.csv"))

figure_concentration <- ggplot2::ggplot(
  data = gas_data,
  mapping = ggplot2::aes(x = factor(batch), y = concentration)
) +
  ggplot2::geom_boxplot(outlier.size = 0.5) +
  ggplot2::facet_wrap(facets = ggplot2::vars(gas), scales = "free_y") +
  ggplot2::labs(
    title = "Concentration by batch, per gas",
    x = "Batch", y = "Concentration (ppmv)"
  ) +
  ggplot2::theme_minimal()

ggplot2::ggsave(filename = file.path(path_figures, "01_concentration.png"),
                plot = figure_concentration, width = 10, height = 6, dpi = 150)


# ---- 6. Save the clean data -------------------------------------------------

saveRDS(object = gas_data,
        file = file.path(path_processed_data, "gas_sensor.rds"))
cat("\nSaved data/processed/gas_sensor.rds\n")
