# =============================================================================
# n02_build_nhanes.R  (NHANES version: one analysis file)
#
# Unit: one adult examined in NHANES, 1999-2000 to 2015-2016 (9 cycles).
# Outcome: death from any cause within 36 months of the exam
#          (public-use Linked Mortality Files, follow-up to Dec 31, 2019;
#          every survivor examined by Dec 2016 has at least 36 months).
# Predictors: age, sex, and the routine blood tests measured in EVERY cycle
#          (23 chemistry + 20 blood count markers = 43, SI units).
# Kept for later analyses, NOT predictors: race/ethnicity, poverty ratio,
#          BMI, survey weights and design, and CRP (missing 2011-2014).
#
# Inclusion: age 20-79 (age is top-coded at 85 before 2007 and at 80 from
#   2007, so 20-79 is the range coded the same way in every cycle), examined,
#   not pregnant, eligible for mortality linkage, all blood tests present.
#
# Output: data/processed/nhanes.rds
#         outputs/tables/n02_cohort_by_cycle.csv
# =============================================================================

source(file = here::here("R", "00_setup.R"))

nhanes_dir <- file.path(path_raw_data, "nhanes")
cycles <- read.csv(file = file.path(nhanes_dir, "cycles.csv"), stringsAsFactors = FALSE)

read_table <- function(table_name) {
  # read.xport() reads a SAS transport (.xpt) file into a data frame
  return(foreign::read.xport(file = file.path(nhanes_dir, paste0(table_name, ".xpt"))))
}

# Chemistry markers measured in every cycle, in SI units. Four markers were
# renamed between cycles (LBX... vs LBD...); coalesce_names() takes whichever
# name a cycle uses.
CHEM <- c(albumin = "LBDSALSI", alt = "LBXSATSI", ast = "LBXSASSI", bun = "LBDSBUSI",
          calcium = "LBDSCASI", cholesterol = "LBDSCHSI", bicarbonate = "LBXSC3SI",
          ggt = "LBXSGTSI", glucose = "LBDSGLSI", iron = "LBDSIRSI", phosphorus = "LBDSPHSI",
          bilirubin = "LBDSTBSI", total_protein = "LBDSTPSI", triglycerides = "LBDSTRSI",
          uric_acid = "LBDSUASI", creatinine = "LBDSCRSI", sodium = "LBXSNASI",
          potassium = "LBXSKSI", chloride = "LBXSCLSI", osmolality = "LBXSOSSI",
          globulin = "LBDSGBSI")
RENAMED <- list(alp = c("LBXSAPSI", "LBDSAPSI"), ldh = c("LBXSLDSI", "LBDSLDSI"))
CBC <- c(wbc = "LBXWBCSI", lymph_pct = "LBXLYPCT", mono_pct = "LBXMOPCT", neut_pct = "LBXNEPCT",
         eos_pct = "LBXEOPCT", baso_pct = "LBXBAPCT", lymph_n = "LBDLYMNO", mono_n = "LBDMONO",
         neut_n = "LBDNENO", eos_n = "LBDEONO", baso_n = "LBDBANO", rbc = "LBXRBCSI",
         hemoglobin = "LBXHGB", hematocrit = "LBXHCT", mcv = "LBXMCVSI", mch = "LBXMCHSI",
         mchc = "LBXMC", rdw = "LBXRDW", platelets = "LBXPLTSI", mpv = "LBXMPSI")

coalesce_names <- function(data, candidates) {
  out <- rep(x = NA_real_, times = nrow(data))
  for (name in candidates) {
    if (name %in% names(data)) {
      # Fill only the values that are still missing
      still_missing <- is.na(out)
      out[still_missing] <- data[[name]][still_missing]
    }
  }
  return(out)
}

read_mortality <- function(cycle_label) {
  file_name <- paste0("NHANES_", sub(pattern = "-", replacement = "_", x = cycle_label),
                      "_MORT_2019_PUBLIC.dat")
  # Column positions from CDC's R_ReadInProgramAllSurveys.R
  mort <- read.fwf(file = file.path(nhanes_dir, file_name),
                   widths = c(6, 8, 1, 1, 3, 1, 1, 21, 3, 3),
                   col.names = c("SEQN", "skip1", "eligstat", "mortstat", "ucod_leading",
                                 "diabetes_mcod", "hyperten_mcod", "skip2", "permth_int", "permth_exm"),
                   na.strings = c(".", ""), colClasses = "character")
  # suppressWarnings(): blank fields become NA when converted to numbers
  out <- data.frame(SEQN = as.integer(mort$SEQN),
                    eligstat = as.integer(mort$eligstat),
                    mortstat = suppressWarnings(as.integer(mort$mortstat)),
                    ucod_leading = suppressWarnings(as.integer(mort$ucod_leading)),
                    permth_exm = suppressWarnings(as.integer(mort$permth_exm)))
  return(out)
}

rows <- list()
for (i in seq_len(nrow(cycles))) {
  demo <- read_table(table_name = cycles$DEMO[i])
  bio <- read_table(table_name = cycles$BIO[i])
  cbc <- read_table(table_name = cycles$CBC[i])
  bmx <- read_table(table_name = cycles$BMX[i])

  one <- data.frame(SEQN = demo$SEQN, cycle = cycles$cycle[i], cycle_index = i,
                    age = demo$RIDAGEYR, female = as.integer(demo$RIAGENDR == 2),
                    race_eth = demo$RIDRETH1, poverty_ratio = demo$INDFMPIR,
                    pregnant = demo$RIDEXPRG, examined = demo$RIDSTATR,
                    weight_mec = demo$WTMEC2YR, psu = demo$SDMVPSU, strata = demo$SDMVSTRA)
  chem <- data.frame(SEQN = bio$SEQN)
  for (k in names(CHEM)) {
    chem[[k]] <- bio[[CHEM[[k]]]]
  }
  for (k in names(RENAMED)) {
    chem[[k]] <- coalesce_names(data = bio, candidates = RENAMED[[k]])
  }
  blood <- data.frame(SEQN = cbc$SEQN)
  for (k in names(CBC)) {
    blood[[k]] <- cbc[[CBC[[k]]]]
  }
  body <- data.frame(SEQN = bmx$SEQN, bmi = bmx$BMXBMI, waist = bmx$BMXWAIST)

  # all.x = TRUE keeps every person in DEMO, even with no lab results
  one <- one |>
    merge(x = _, y = chem, by = "SEQN", all.x = TRUE) |>
    merge(x = _, y = blood, by = "SEQN", all.x = TRUE) |>
    merge(x = _, y = body, by = "SEQN", all.x = TRUE)

  # CRP: mg/dL in 1999-2010 (LBXCRP); high-sensitivity mg/L in 2015-16 (LBXHSCRP).
  # Stored separately, exactly as published, with its unit.
  one$crp_mg_dl <- NA_real_
  one$hscrp_mg_l <- NA_real_
  if (!is.na(cycles$CRP[i])) {
    crp <- read_table(table_name = cycles$CRP[i])
    # match() gives, for each person in `one`, their row number in `crp`
    crp_row <- match(x = one$SEQN, table = crp$SEQN)
    if ("LBXCRP" %in% names(crp)) {
      one$crp_mg_dl <- crp$LBXCRP[crp_row]
    }
    if ("LBXHSCRP" %in% names(crp)) {
      one$hscrp_mg_l <- crp$LBXHSCRP[crp_row]
    }
  }

  mortality <- read_mortality(cycle_label = cycles$cycle[i])
  one <- merge(x = one, y = mortality, by = "SEQN", all.x = TRUE)
  rows[[i]] <- one
  cat(cycles$cycle[i], ":", nrow(one), "participants\n")
}
# bind_rows() stacks the 9 cycle tables on top of each other
all_people <- bind_rows(rows)

BIOMARKERS <- c(names(CHEM), names(RENAMED), names(CBC))

# ---- Inclusion, step by step (counts printed for the methods section) -------
# Each condition is TRUE for the people who pass that step.
inclusion_conditions <- list(
  "All participants"               = rep(x = TRUE, times = nrow(all_people)),
  "Age 20-79"                      = all_people$age >= 20 & all_people$age <= 79,
  "Examined at the MEC"            = all_people$examined == 2,
  "Not pregnant"                   = is.na(all_people$pregnant) | all_people$pregnant != 1,
  "Eligible for mortality linkage" = !is.na(all_people$eligstat) & all_people$eligstat == 1,
  "All 43 blood tests present"     = stats::complete.cases(all_people[, BIOMARKERS])
)

keep <- rep(x = TRUE, times = nrow(all_people))
steps <- list()
for (label in names(inclusion_conditions)) {
  # A person stays in only if they passed every step so far
  keep <- keep & inclusion_conditions[[label]]
  steps[[label]] <- data.frame(step = label, remaining = sum(keep))
}
exclusions <- bind_rows(steps)
# excluded = people lost at this step: the previous step's count minus this one.
# lag() shifts the column down one row, so the first step has no previous count (NA).
exclusions$excluded <- dplyr::lag(x = exclusions$remaining) - exclusions$remaining
print(exclusions)
# Saved so n14_diagrams.R can draw the CONSORT-style sample flow from real counts
write_csv(x = exclusions, file = file.path(path_tables, "n02_exclusions.csv"))

nhanes <- all_people[keep, ]
nhanes$death_3y <- as.integer(nhanes$mortstat == 1 & nhanes$permth_exm <= 36)
nhanes$followup_months <- nhanes$permth_exm
nhanes$race_eth <- factor(x = nhanes$race_eth, levels = 1:5,
                          labels = c("Mexican American", "Other Hispanic", "NH White",
                                     "NH Black", "Other incl. Asian"))
cat("Minimum follow-up among survivors (months):",
    min(nhanes$permth_exm[nhanes$mortstat == 0], na.rm = TRUE), "\n")

by_cycle <- nhanes |>
  group_by(cycle) |>
  summarise(
    n = n(), deaths_3y = sum(death_3y), death_rate = mean(death_3y),
    mean_age = mean(age), share_female = mean(female),
    share_mexican_american = mean(race_eth == "Mexican American"),
    share_nh_black = mean(race_eth == "NH Black"),
    share_other_incl_asian = mean(race_eth == "Other incl. Asian"),
    crp_available = mean(!is.na(crp_mg_dl) | !is.na(hscrp_mg_l)),
    .groups = "drop"
  )
print(as.data.frame(by_cycle), digits = 3)
write_csv(x = by_cycle, file = file.path(path_tables, "n02_cohort_by_cycle.csv"))

attr(nhanes, "biomarkers") <- BIOMARKERS
saveRDS(object = nhanes, file = file.path(path_processed_data, "nhanes.rds"))
cat("Saved", nrow(nhanes), "adults,", sum(nhanes$death_3y), "deaths within 3 years\n")
