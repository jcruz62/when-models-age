# =============================================================================
# 02_eda_pca.R  (Phase 1-2: exploratory PCA, ch 10)
#
# Fit PCA on the TRAINING batches only, then project the validation batches
# into the same PC space. If later batches sit in a different region of the
# PC1-PC2 plot, the input distribution has moved (covariate shift).
# Test batches 9-10 stay locked away.
#
# Output: outputs/figures/02_pca_scree.png
#         outputs/figures/02_pca_by_gas.png
#         outputs/figures/02_pca_by_batch.png   (Figure 2)
# =============================================================================

source(file = here::here("R", "00_setup.R"))

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))

training_rows   <- gas_data$batch %in% TRAIN_BATCHES
validation_rows <- gas_data$batch %in% VALIDATE_BATCHES

cat("Training rows:", sum(training_rows),
    " | Validation rows:", sum(validation_rows), "\n")


# ---- 1. Fit PCA on training data only ---------------------------------------
# center = TRUE and scale. = TRUE standardize each feature using the
# TRAINING mean and SD. prcomp() stores those, and predict() reuses them
# on new data, so no information from later batches leaks in.

pca_fit <- prcomp(x = gas_data[training_rows, FEATURE_NAMES],
                  center = TRUE,
                  scale. = TRUE)

# Proportion of variance explained by each PC = eigenvalue / total.
# sdev holds the square roots of the eigenvalues.
variance_explained <- pca_fit$sdev^2 / sum(pca_fit$sdev^2)

cat("Variance explained by PC1-PC5:",
    round(x = variance_explained[1:5], digits = 3), "\n")
cat("PCs needed for 90% of variance:",
    which(cumsum(variance_explained) >= 0.90)[1], "\n")

scree_data <- data.frame(pc = 1:20,
                         variance_explained = variance_explained[1:20])

figure_scree <- ggplot2::ggplot(
  data = scree_data,
  mapping = ggplot2::aes(x = pc, y = variance_explained)
) +
  ggplot2::geom_line() +
  ggplot2::geom_point() +
  ggplot2::labs(title = "Scree plot (PCA fit on training batches)",
                x = "Principal component", y = "Proportion of variance") +
  ggplot2::theme_minimal()

ggplot2::ggsave(filename = file.path(path_figures, "02_pca_scree.png"),
                plot = figure_scree, width = 6, height = 4, dpi = 150)


# ---- 2. Project training + validation batches -------------------------------

rows_to_plot <- training_rows | validation_rows

pc_scores <- predict(object = pca_fit,
                     newdata = gas_data[rows_to_plot, FEATURE_NAMES])

pca_plot_data <- data.frame(
  PC1   = pc_scores[, 1],
  PC2   = pc_scores[, 2],
  gas   = gas_data$gas[rows_to_plot],
  batch = factor(gas_data$batch[rows_to_plot]),
  split = ifelse(test = gas_data$batch[rows_to_plot] %in% TRAIN_BATCHES,
                 yes = "train", no = "validate")
)

axis_x <- paste0("PC1 (", round(100 * variance_explained[1], 1), "%)")
axis_y <- paste0("PC2 (", round(100 * variance_explained[2], 1), "%)")

figure_by_gas <- ggplot2::ggplot(
  data = pca_plot_data,
  mapping = ggplot2::aes(x = PC1, y = PC2, colour = gas)
) +
  ggplot2::geom_point(alpha = 0.4, size = 0.8) +
  ggplot2::facet_wrap(facets = ggplot2::vars(split)) +
  ggplot2::labs(title = "PCA scores coloured by gas", x = axis_x, y = axis_y) +
  ggplot2::theme_minimal()

ggplot2::ggsave(filename = file.path(path_figures, "02_pca_by_gas.png"),
                plot = figure_by_gas, width = 10, height = 4.5, dpi = 150)

figure_by_batch <- ggplot2::ggplot(
  data = pca_plot_data,
  mapping = ggplot2::aes(x = PC1, y = PC2, colour = batch)
) +
  ggplot2::geom_point(alpha = 0.4, size = 0.8) +
  ggplot2::labs(
    title = "PCA scores coloured by batch",
    subtitle = "Visual separation is a hint of drift, not proof of worse predictions",
    x = axis_x, y = axis_y
  ) +
  ggplot2::theme_minimal()

ggplot2::ggsave(filename = file.path(path_figures, "02_pca_by_batch.png"),
                plot = figure_by_batch, width = 7, height = 5, dpi = 150)

saveRDS(object = pca_fit, file = file.path(path_processed_data, "pca_fit_train.rds"))
