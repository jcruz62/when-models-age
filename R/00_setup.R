# =============================================================================
# 00_setup.R
# Shared settings for every script: packages, folder paths, gas names,
# batch timeline, and the train / validate / test split.
#
# Every numbered script starts with:  source(here::here("R", "00_setup.R"))
# so if you change a setting here, it changes everywhere.
# =============================================================================


# ---- 1. Packages ------------------------------------------------------------
# The vector below lists every package the project uses.
# The loop installs any that are missing, then loads them with library().

required_packages <- c(
  "here",          # builds file paths from the project root (no setwd needed)
  "dplyr",         # data wrangling: filter(), mutate(), group_by(), summarise()
  "tidyr",         # reshaping: pivot_longer(), pivot_wider()
  "readr",         # write_csv() for saving tables
  "ggplot2",       # plots
  "glmnet",        # lasso / ridge multinomial logistic regression (ch 6)
  "class",         # knn() (ch 2, 4)
  "rpart",         # decision trees (ch 8)
  "randomForest",  # random forests (ch 8)
  "pROC"           # AUC for the domain-classifier drift detector (ch 4)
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


# ---- 4. Gas labels ------------------------------------------------------------
# The files code each gas as 1-6. We trust the file codes (see the
# "Dataset & Methods Findings" note: UCI's per-gas count table has its
# column names in the wrong order, but the file codes match UCI's
# documented concentration ranges).

GAS_LABELS <- c(
  "1" = "Ethanol",
  "2" = "Ethylene",
  "3" = "Ammonia",
  "4" = "Acetaldehyde",
  "5" = "Acetone",
  "6" = "Toluene"
)


# ---- 5. Batch timeline ------------------------------------------------------
# Batches are NOT evenly spaced in time, so plots should use month, not
# batch number. month_mid is the average of the months in each batch.

BATCH_INFO <- data.frame(
  batch = 1:10,
  months_label = c("1-2", "3,4,8,9,10", "11-13", "14-15", "16",
                   "17-20", "21", "22-23", "24,30", "36"),
  month_mid = c(1.5, 6.8, 12, 14.5, 16, 18.5, 21, 22.5, 27, 36),
  documented_n = c(445, 1244, 1586, 161, 197, 2300, 3613, 294, 470, 3600)
)


# ---- 6. Evaluation design -----------------------------------------------------
# Primary chronological split (from the project reference, Section 8).
# RULE: nothing in TEST_BATCHES is looked at until every modeling and
# threshold choice is frozen. Only 06_final_test.R touches them.

TRAIN_BATCHES    <- 1:6
VALIDATE_BATCHES <- 7:8
TEST_BATCHES     <- 9:10

# "Setup A": train on batch 1 only and watch performance on every later batch.
# This gives the longest performance-over-time curve. No tuning is done on
# the later batches, so looking at them is not leakage for this setup.
SETUP_A_TRAIN_BATCHES <- 1


# ---- 7. Feature names -------------------------------------------------------
# 16 sensors x 8 features = 128 columns, named f001 ... f128.
# f001-f008 = sensor 1, f009-f016 = sensor 2, and so on.

FEATURE_NAMES <- sprintf(fmt = "f%03d", 1:128)


# ---- 8. Helper functions ----------------------------------------------------
source(file = here::here("R", "utils.R"))
