# =============================================================================
# 00_setup.R
# Shared settings for every script: packages, folder paths and the seed.
# NHANES-specific settings (predictors, cycle split, model functions) live
# in n00_nhanes_setup.R, which sources this file.
#
# Every numbered script starts with:  source(here::here("R", "00_setup.R"))
# so if you change a setting here, it changes everywhere.
#
# Code style used in every script:
#   - Everyday tidyverse functions (dplyr, tidyr, ggplot2, readr) are written
#     plain: filter(), mutate(), ggplot(). Modelling packages keep their name in
#     front, e.g. glmnet::cv.glmnet(), so it's clear where each one comes from.
#   - The native pipe |> passes the left side into the next function:
#       data |> filter(age >= 20)   is the same as   filter(data, age >= 20)
#     For our own functions we name the argument and mark the spot with "_":
#       rows |> transform_predictors(data = _)
#   - Loops and if / else are written out in full, and every argument is named.
#   - Results built in a loop are collected in a list, then stacked into one
#     table with dplyr::bind_rows().
# =============================================================================


# ---- 1. Packages ------------------------------------------------------------
# The vector below lists every package the project uses.
# The loop installs any that are missing, then loads them with library().

required_packages <- c(
  # Modelling and statistics packages: always called as package::function()
  "here",          # builds file paths from the project root (no setwd needed)
  "glmnet",        # lasso / ridge logistic regression (ch 6)
  "class",         # knn() (ch 2, 4)
  "rpart",         # decision trees (ch 8)
  "randomForest",  # random forests (ch 8)
  "pROC",          # AUC and DeLong confidence intervals (ch 4)
  "FNN",           # fast nearest neighbours for KNN on 39,000 people (ch 2, 4)
  "MASS",          # lda() linear discriminant analysis (ch 4)
  "rpart.plot",    # drawing the decision tree (ch 8)
  "survival",      # Kaplan-Meier time-to-failure curves
  "foreign",       # read.xport() for the NHANES .XPT files
  # Everyday tidyverse packages: called without a prefix (filter(), ggplot()).
  # They are loaded LAST on purpose: when two packages share a function name,
  # the one loaded last wins. MASS also has a select(), so loading dplyr after
  # it makes select() mean dplyr's version.
  "readr",         # write_csv() for saving tables
  "tidyr",         # reshaping: pivot_wider()
  "ggplot2",       # plots
  "dplyr"          # data wrangling: filter(), mutate(), group_by(), summarise()
)

for (package_name in required_packages) {
  # requireNamespace() returns TRUE if the package is installed.
  # quietly = TRUE stops it from printing messages.
  is_installed <- requireNamespace(package_name, quietly = TRUE)

  if (!is_installed) {
    install.packages(pkgs = package_name)
  }

  # character.only = TRUE tells library() that package_name is a variable
  # holding the name, not the literal name "package_name".
  library(package = package_name, character.only = TRUE)
}


# ---- 2. Folder paths ----------------------------------------------------------
# here() finds the project root (the folder with when-models-age.Rproj),
# so these paths work no matter where you run the script from.

path_raw_data       <- here::here("data", "raw")
path_processed_data <- here::here("data", "processed")
path_figures        <- here::here("outputs", "figures")
path_tables         <- here::here("outputs", "tables")


# ---- 3. Reproducibility -----------------------------------------------------
# One master seed. Scripts call set.seed(seed = MASTER_SEED) once at the top.

MASTER_SEED <- 227


# ---- 4. Helper functions ----------------------------------------------------
source(file = here::here("R", "utils.R"))
