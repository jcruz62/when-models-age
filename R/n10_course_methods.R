# =============================================================================
# n10_course_methods.R  (NHANES: course-method diagnostics and comparisons)
#
# Run after the locked final test. The primary model (lasso) and every locked
# choice are unchanged; these analyses show the course methods and are
# reported as supplementary / exploratory.
#
#   Ch 4  Logistic regression (no penalty) and LDA alongside the others;
#         ROC curves; a confusion matrix at a risk cutoff fixed on the
#         training years (top 10% predicted risk), with sensitivity,
#         specificity, PPV and NPV for each later cycle
#   Ch 5  KNN with k chosen by 5-fold cross-validation (error vs k);
#         bootstrap 95% CIs for AUC (1,000 resamples) next to DeLong CIs
#   Ch 6  Lasso: CV curve over lambda and the kept coefficients;
#         ridge (alpha = 0) vs lasso (alpha = 1)
#   Ch 8  The pruned tree drawn; random-forest variable importance
#   Ch 10 PCA scree and score plots; k-means clusters of blood profiles,
#         and how the share of each cluster changes by cycle
#
# Output: outputs/tables/n10_*.csv, outputs/figures/n10_*.png
# =============================================================================

source(file = here::here("R", "n00_nhanes_setup.R"))
set.seed(seed = MASTER_SEED)
LATER <- c(VALIDATE_CYCLES, TEST_CYCLES)
train_df <- nhanes[nhanes$period == "train", ]
x_raw_train <- transform_predictors(data = train_df)
scaler <- fit_scaler(training_x = x_raw_train)
x_train <- apply_scaler(x = x_raw_train, scaler = scaler)
y_train <- train_df$death_3y
scaled_x <- function(rows) {
  return(apply_scaler(x = transform_predictors(data = rows), scaler = scaler))
}


# ---- Ch 5: KNN, k chosen by 5-fold cross-validated AUC ------------------------
K_GRID <- c(5, 10, 25, 50, 100, 200, 400, 800, 1600)
folds <- sample(x = rep(x = 1:5, length.out = nrow(train_df)))
knn_rows <- list()
for (k in K_GRID) {
  risk <- numeric(length = nrow(train_df))
  for (f in 1:5) {
    neighbours <- FNN::get.knnx(data = x_train[folds != f, ], query = x_train[folds == f, ], k = k)$nn.index
    y_fold <- y_train[folds != f]
    risk[folds == f] <- rowMeans(matrix(data = y_fold[neighbours], nrow = sum(folds == f)))
  }
  knn_rows[[length(knn_rows) + 1]] <- data.frame(k = k, cv_auc = auc_of(outcome = y_train, risk = risk))
}
knn_table <- do.call(what = rbind, args = knn_rows)
best_k <- knn_table$k[which.max(knn_table$cv_auc)]
print(knn_table, digits = 3)
cat("Best k by CV AUC:", best_k, "\n")
readr::write_csv(x = knn_table, file = file.path(path_tables, "n10_knn_k.csv"))
figure_k <- ggplot2::ggplot(data = knn_table, mapping = ggplot2::aes(x = k, y = cv_auc)) +
  ggplot2::geom_line(linewidth = 1, colour = "#2F6F8F") +
  ggplot2::geom_point(size = 2.5, colour = "#2F6F8F") +
  ggplot2::geom_vline(xintercept = best_k, linetype = "dashed", colour = "grey40") +
  ggplot2::scale_x_log10(breaks = K_GRID) +
  ggplot2::labs(title = "KNN: 5-fold cross-validated AUC by number of neighbours (1999-2006)",
                subtitle = paste0("Dashed line = chosen k (", best_k, "); small k overfits a 2-3% outcome"),
                x = "k (log scale)", y = "Cross-validated AUC") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "n10_knn_k.png"), plot = figure_k, width = 8, height = 4.5, dpi = 150)


# ---- Fit every model on 1999-2006 ----------------------------------------------
lasso_fit <- fit_nhanes_model(model_name = "lasso", train_rows = train_df)
forest_fit <- fit_nhanes_model(model_name = "forest", train_rows = train_df)
tree_fit <- fit_nhanes_model(model_name = "tree", train_rows = train_df)
knn_fit <- fit_nhanes_model(model_name = "knn", train_rows = train_df)
knn_fit$model$k <- best_k
set.seed(seed = MASTER_SEED)
ridge_cv <- glmnet::cv.glmnet(x = x_train, y = y_train, family = "binomial", alpha = 0,
                              standardize = FALSE, type.measure = "auc", nfolds = 5)
logistic <- glm(formula = y ~ ., family = binomial(link = "logit"), data = data.frame(y = y_train, x_train))
lda_fit <- MASS::lda(x = x_train, grouping = factor(y_train))

risk_all_models <- function(rows) {
  x <- scaled_x(rows = rows)
  return(list(
    lasso = predict_risk(fit = lasso_fit, new_rows = rows),
    ridge = as.vector(predict(object = ridge_cv, newx = x, s = "lambda.min", type = "response")),
    logistic = as.vector(predict(object = logistic, newdata = data.frame(x), type = "response")),
    lda = as.vector(predict(object = lda_fit, newdata = x)$posterior[, "1"]),
    knn = predict_risk(fit = knn_fit, new_rows = rows),
    tree = predict_risk(fit = tree_fit, new_rows = rows),
    forest = predict_risk(fit = forest_fit, new_rows = rows)))
}

comparison_rows <- list()
for (c_new in LATER) {
  rows <- nhanes[nhanes$cycle == c_new, ]
  risks <- risk_all_models(rows = rows)
  for (m in names(risks)) {
    comparison_rows[[length(comparison_rows) + 1]] <- data.frame(
      model = m, cycle = c_new, period = rows$period[1],
      auc = auc_of(outcome = rows$death_3y, risk = risks[[m]]),
      observed_expected = observed_expected(outcome = rows$death_3y, risk = risks[[m]]))
  }
}
comparison <- do.call(what = rbind, args = comparison_rows)
readr::write_csv(x = comparison, file = file.path(path_tables, "n10_model_comparison.csv"))
comparison_wide <- tidyr::pivot_wider(data = comparison[, c("model", "cycle", "auc")],
                                      names_from = cycle, values_from = auc)
print(as.data.frame(comparison_wide), digits = 3)
cat("Mean test AUC:\n")
print(round(sort(tapply(X = comparison$auc[comparison$period == "test"],
                        INDEX = comparison$model[comparison$period == "test"], FUN = mean),
                 decreasing = TRUE), 3))


# ---- Ch 6: lasso CV curve, coefficients, ridge ---------------------------------
png(filename = file.path(path_figures, "n10_lasso_cv.png"), width = 1200, height = 750, res = 150)
plot(lasso_fit$model, main = "")
title(main = "Lasso: 5-fold CV AUC across lambda (left dashed line = lambda.min)", line = 2.5, cex.main = 0.9)
dev.off()
png(filename = file.path(path_figures, "n10_ridge_cv.png"), width = 1200, height = 750, res = 150)
plot(ridge_cv, main = "")
title(main = "Ridge: 5-fold CV AUC across lambda (all 45 predictors kept)", line = 2.5, cex.main = 0.9)
dev.off()

lasso_coef <- as.matrix(coef(object = lasso_fit$model, s = "lambda.min"))[-1, 1]
ridge_coef <- as.matrix(coef(object = ridge_cv, s = "lambda.min"))[-1, 1]
coef_table <- data.frame(predictor = names(lasso_coef), lasso = lasso_coef, ridge = ridge_coef[names(lasso_coef)])
coef_table <- coef_table[order(-abs(coef_table$lasso)), ]
readr::write_csv(x = coef_table, file = file.path(path_tables, "n10_coefficients.csv"))
cat("Lasso keeps", sum(lasso_coef != 0), "predictors; ridge keeps", sum(ridge_coef != 0), "\n")
top_coef <- coef_table[1:15, ]
top_coef$predictor <- factor(x = top_coef$predictor, levels = rev(top_coef$predictor))
figure_coef <- ggplot2::ggplot(data = top_coef, mapping = ggplot2::aes(x = lasso, y = predictor, fill = lasso > 0)) +
  ggplot2::geom_col() +
  ggplot2::scale_fill_manual(values = c(`TRUE` = "#B04A25", `FALSE` = "#2F6F8F"),
                             labels = c(`TRUE` = "Higher risk", `FALSE` = "Lower risk"), name = NULL) +
  ggplot2::labs(title = "Lasso: 15 largest coefficients (per 1 SD of the predictor, log-odds of death)",
                subtitle = paste0(sum(lasso_coef != 0), " of 45 predictors kept"), x = "Coefficient", y = NULL) +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "n10_lasso_coefs.png"), plot = figure_coef, width = 8, height = 5.5, dpi = 150)


# ---- Ch 4: ROC curves, confusion matrix at a fixed risk cutoff -----------------
roc_list <- list()
for (c_new in LATER) {
  rows <- nhanes[nhanes$cycle == c_new, ]
  roc_list[[c_new]] <- pROC::roc(response = rows$death_3y, predictor = predict_risk(fit = lasso_fit, new_rows = rows),
                                 levels = c(0, 1), direction = "<", quiet = TRUE)
}
figure_roc <- pROC::ggroc(data = roc_list, legacy.axes = TRUE, linewidth = 0.9) +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  ggplot2::labs(title = "Lasso ROC curves, 3-year death, by cycle",
                subtitle = "Validation 2007-2010, test 2011-2016; the curves nearly overlap",
                x = "1 - specificity (false positive rate)", y = "Sensitivity", colour = "Cycle") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "n10_roc.png"), plot = figure_roc, width = 7, height = 5.5, dpi = 150)

# Cutoff fixed on the TRAINING years: flag the top 10% of predicted risk
risk_cutoff <- quantile(x = predict_risk(fit = lasso_fit, new_rows = train_df), probs = 0.90)
cat("High-risk cutoff (training 90th percentile of predicted risk):", round(risk_cutoff, 4), "\n")
confusion_rows <- list()
for (c_new in c("1999-2006 (training)", LATER)) {
  rows <- if (c_new == "1999-2006 (training)") train_df else nhanes[nhanes$cycle == c_new, ]
  flagged <- predict_risk(fit = lasso_fit, new_rows = rows) >= risk_cutoff
  died <- rows$death_3y == 1
  tp <- sum(flagged & died); fp <- sum(flagged & !died); fn <- sum(!flagged & died); tn <- sum(!flagged & !died)
  confusion_rows[[length(confusion_rows) + 1]] <- data.frame(
    cycle = c_new, flagged_share = mean(flagged), true_pos = tp, false_pos = fp, false_neg = fn, true_neg = tn,
    sensitivity = tp / (tp + fn), specificity = tn / (tn + fp), ppv = tp / (tp + fp), npv = tn / (tn + fn))
}
confusion <- do.call(what = rbind, args = confusion_rows)
print(confusion, digits = 3)
readr::write_csv(x = confusion, file = file.path(path_tables, "n10_confusion.csv"))


# ---- Ch 5: bootstrap CIs for AUC -------------------------------------------------
boot_rows <- list()
for (c_new in LATER) {
  set.seed(seed = MASTER_SEED)
  boot_ci <- pROC::ci.auc(roc_list[[c_new]], method = "bootstrap", boot.n = 1000, progress = "none")
  delong_ci <- pROC::ci.auc(roc_list[[c_new]], method = "delong")
  boot_rows[[length(boot_rows) + 1]] <- data.frame(cycle = c_new, auc = boot_ci[2],
                                                   bootstrap_low = boot_ci[1], bootstrap_high = boot_ci[3],
                                                   delong_low = delong_ci[1], delong_high = delong_ci[3])
}
boot_table <- do.call(what = rbind, args = boot_rows)
print(boot_table, digits = 3)
readr::write_csv(x = boot_table, file = file.path(path_tables, "n10_bootstrap_auc.csv"))


# ---- Ch 8: tree drawn, forest importance ----------------------------------------
png(filename = file.path(path_figures, "n10_tree.png"), width = 1500, height = 900, res = 150)
rpart.plot::rpart.plot(x = tree_fit$model, type = 2, extra = 104, under = TRUE, faclen = 0, tweak = 1.1,
                       main = "Pruned classification tree (equal priors), 1999-2006")
dev.off()
importance <- randomForest::importance(x = forest_fit$model)
importance_df <- data.frame(predictor = rownames(importance), decrease_gini = importance[, "MeanDecreaseGini"])
importance_df <- importance_df[order(-importance_df$decrease_gini), ][1:15, ]
importance_df$predictor <- factor(x = importance_df$predictor, levels = rev(importance_df$predictor))
figure_imp <- ggplot2::ggplot(data = importance_df, mapping = ggplot2::aes(x = decrease_gini, y = predictor)) +
  ggplot2::geom_col(fill = "#2F6F8F") +
  ggplot2::labs(title = "Random forest: 15 most important predictors", subtitle = "Mean decrease in Gini impurity",
                x = "Importance", y = NULL) +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "n10_forest_importance.png"), plot = figure_imp, width = 8, height = 5.5, dpi = 150)


# ---- Ch 10: PCA scree and scores ------------------------------------------------
biomarker_cols <- BIOMARKERS
pca <- prcomp(x = x_train[, biomarker_cols], center = FALSE, scale. = FALSE)
share <- pca$sdev^2 / sum(pca$sdev^2)
scree <- data.frame(component = seq_along(share), share = share, cumulative = cumsum(share))[1:20, ]
readr::write_csv(x = scree, file = file.path(path_tables, "n10_pca_scree.csv"))
cat("PC1-3 shares:", round(share[1:3], 3), "; PCs for 80%:", which(cumsum(share) >= 0.8)[1], "\n")
for (pc in 1:2) {
  loadings <- pca$rotation[, pc]
  top <- loadings[order(-abs(loadings))][1:5]
  cat("PC", pc, "top loadings:", paste0(names(top), " ", round(top, 2), collapse = ", "), "\n")
}
figure_scree <- ggplot2::ggplot(data = scree, mapping = ggplot2::aes(x = component)) +
  ggplot2::geom_col(mapping = ggplot2::aes(y = share), fill = "#2F6F8F") +
  ggplot2::geom_line(mapping = ggplot2::aes(y = cumulative), colour = "#B04A25", linewidth = 1) +
  ggplot2::geom_point(mapping = ggplot2::aes(y = cumulative), colour = "#B04A25") +
  ggplot2::labs(title = "PCA of the 43 blood tests (1999-2006): variance explained",
                subtitle = "Bars = each component; line = cumulative", x = "Principal component", y = "Share of variance") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "n10_pca_scree.png"), plot = figure_scree, width = 8, height = 4.5, dpi = 150)

score_rows <- c(which(y_train == 1), sample(x = which(y_train == 0), size = 2000))
scores <- data.frame(pca$x[score_rows, 1:2], outcome = ifelse(test = y_train[score_rows] == 1,
                                                              yes = "Died within 3 years", no = "Survived (random 2,000)"))
figure_scores <- ggplot2::ggplot(data = scores, mapping = ggplot2::aes(x = PC1, y = PC2, colour = outcome)) +
  ggplot2::geom_point(alpha = 0.5, size = 1.2) +
  ggplot2::scale_colour_manual(values = c("Died within 3 years" = "#B04A25", "Survived (random 2,000)" = "#9FB3C2")) +
  ggplot2::labs(title = "PCA scores of the blood tests, 1999-2006",
                subtitle = paste0("PC1 ", round(100 * share[1]), "%, PC2 ", round(100 * share[2]), "% of variance"),
                colour = NULL) +
  ggplot2::theme_minimal() + ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(filename = file.path(path_figures, "n10_pca_scores.png"), plot = figure_scores, width = 7, height = 5.5, dpi = 150)


# ---- Ch 10: k-means clusters of blood profiles ---------------------------------
x_bio <- x_train[, biomarker_cols]
elbow <- data.frame(k = 1:8, within_ss = NA_real_)
for (k in 1:8) {
  set.seed(seed = MASTER_SEED)
  elbow$within_ss[k] <- stats::kmeans(x = x_bio, centers = k, nstart = 10, iter.max = 50)$tot.withinss
}
readr::write_csv(x = elbow, file = file.path(path_tables, "n10_kmeans_elbow.csv"))
figure_elbow <- ggplot2::ggplot(data = elbow, mapping = ggplot2::aes(x = k, y = within_ss)) +
  ggplot2::geom_line(linewidth = 1, colour = "#2F6F8F") + ggplot2::geom_point(size = 2.5, colour = "#2F6F8F") +
  ggplot2::labs(title = "k-means on the 43 blood tests: total within-cluster sum of squares",
                x = "Number of clusters k", y = "Within-cluster SS") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "n10_kmeans_elbow.png"), plot = figure_elbow, width = 7, height = 4.5, dpi = 150)

K_CLUSTERS <- 4
set.seed(seed = MASTER_SEED)
clusters <- stats::kmeans(x = x_bio, centers = K_CLUSTERS, nstart = 25, iter.max = 100)
assign_cluster <- function(rows) {
  x <- scaled_x(rows = rows)[, biomarker_cols]
  distances <- sapply(X = 1:K_CLUSTERS, FUN = function(j) rowSums(sweep(x = x, MARGIN = 2, STATS = clusters$centers[j, ])^2))
  return(apply(X = distances, MARGIN = 1, FUN = which.min))
}
nhanes$cluster <- assign_cluster(rows = nhanes)
for (j in 1:K_CLUSTERS) {
  centre <- clusters$centers[j, ]
  top <- centre[order(-abs(centre))][1:4]
  cat("Cluster", j, ": training share", round(mean(clusters$cluster == j), 3),
      "| 3-year death rate", round(mean(train_df$death_3y[clusters$cluster == j]), 3),
      "| mean age", round(mean(train_df$age[clusters$cluster == j]), 1),
      "| defining tests:", paste0(names(top), " ", round(top, 1), collapse = ", "), "\n")
}
cluster_share <- as.data.frame(prop.table(table(cycle = nhanes$cycle, cluster = nhanes$cluster), margin = 1))
names(cluster_share)[names(cluster_share) == "Freq"] <- "share"
readr::write_csv(x = cluster_share, file = file.path(path_tables, "n10_kmeans_shares.csv"))
print(tidyr::pivot_wider(data = cluster_share, names_from = cluster, values_from = share), digits = 2)
cluster_share$year <- cycle_year(cycle_label = as.character(cluster_share$cycle))
figure_clusters <- ggplot2::ggplot(data = cluster_share,
                                   mapping = ggplot2::aes(x = year, y = share, colour = factor(cluster))) +
  ggplot2::geom_line(linewidth = 1) + ggplot2::geom_point(size = 2) +
  ggplot2::annotate(geom = "rect", xmin = 2006.5, xmax = Inf, ymin = -Inf, ymax = Inf, alpha = 0.06) +
  ggplot2::labs(title = "Share of adults in each blood-profile cluster (k-means fit on 1999-2006)",
                subtitle = "Later cycles assigned to the nearest training cluster centre",
                x = "Cycle (middle year)", y = "Share of cycle", colour = "Cluster") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "n10_kmeans_shares.png"), plot = figure_clusters, width = 8, height = 4.5, dpi = 150)
