# n01_download_nhanes.R  (NHANES version of "When Models Age")
#
# Downloads, for the 9 NHANES cycles 1999-2000 ... 2015-2016:
#   DEMO   demographics, survey weights and design variables
#   BIO    standard biochemistry profile (albumin, creatinine, glucose, ...)
#   CBC    complete blood count (white cells, lymphocyte %, MCV, RDW, ...)
#   BMX    body measures (BMI, waist)
#   CRP    C-reactive protein (1999-2010 only; high-sensitivity CRP in 2015-16;
#          NOT measured in 2011-2014)
# and the public-use Linked Mortality Files (deaths through Dec 31, 2019).
#
# Files are saved unchanged into data/raw/nhanes/ (ignored by git).
# Run once; files that already exist are skipped.

source(file = here::here("R", "00_setup.R"))

nhanes_dir <- file.path(path_raw_data, "nhanes")
dir.create(path = nhanes_dir, showWarnings = FALSE, recursive = TRUE)

# One row per cycle: the start year used in CDC's URLs, the file-name suffix,
# and the table names, which changed over the years.
cycles <- data.frame(
  cycle  = c("1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008",
             "2009-2010", "2011-2012", "2013-2014", "2015-2016"),
  year   = c(1999, 2001, 2003, 2005, 2007, 2009, 2011, 2013, 2015),
  DEMO   = c("DEMO", "DEMO_B", "DEMO_C", "DEMO_D", "DEMO_E", "DEMO_F", "DEMO_G", "DEMO_H", "DEMO_I"),
  BIO    = c("LAB18", "L40_B", "L40_C", "BIOPRO_D", "BIOPRO_E", "BIOPRO_F", "BIOPRO_G", "BIOPRO_H", "BIOPRO_I"),
  CBC    = c("LAB25", "L25_B", "L25_C", "CBC_D", "CBC_E", "CBC_F", "CBC_G", "CBC_H", "CBC_I"),
  BMX    = c("BMX", "BMX_B", "BMX_C", "BMX_D", "BMX_E", "BMX_F", "BMX_G", "BMX_H", "BMX_I"),
  CRP    = c("LAB11", "L11_B", "L11_C", "CRP_D", "CRP_E", "CRP_F", NA, NA, "HSCRP_I"),
  stringsAsFactors = FALSE
)
write.csv(x = cycles, file = file.path(nhanes_dir, "cycles.csv"), row.names = FALSE)

# R stops any download after 60 seconds by default, and the CDC server can be
# slower than that for the larger files, so allow up to 10 minutes per file.
options(timeout = max(600, getOption(x = "timeout")))

download_if_missing <- function(url, destination, attempts = 3) {
  if (file.exists(destination) && file.size(destination) > 1000) {
    return(invisible("skipped"))
  }
  # Download to a temporary ".part" file first, and only rename it once the
  # download has finished. This way a cut-off download never leaves a broken
  # file behind that a rerun would skip as if it were complete.
  part_file <- paste0(destination, ".part")
  for (attempt in seq_len(attempts)) {
    status <- tryCatch(
      expr = download.file(url = url, destfile = part_file, mode = "wb", quiet = TRUE),
      error = function(e) 1
    )
    if (status == 0 && file.exists(part_file) && file.size(part_file) > 1000) {
      file.rename(from = part_file, to = destination)
      cat("  downloaded", basename(destination), "\n")
      return(invisible("downloaded"))
    }
    unlink(x = part_file)
    cat("  attempt", attempt, "failed for", basename(destination), "\n")
  }
  stop(paste("Download failed after", attempts, "attempts:", url))
}

# 1. NHANES tables (SAS transport .xpt files)
for (i in seq_len(nrow(cycles))) {
  for (table_type in c("DEMO", "BIO", "CBC", "BMX", "CRP")) {
    table_name <- cycles[[table_type]][i]
    if (is.na(table_name)) {
      next
    }
    url <- paste0("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/", cycles$year[i],
                  "/DataFiles/", table_name, ".xpt")
    download_if_missing(url = url, destination = file.path(nhanes_dir, paste0(table_name, ".xpt")))
  }
  cat(cycles$cycle[i], "done\n")
}

# 2. Linked Mortality Files (fixed-width text)
mortality_base <- "https://ftp.cdc.gov/pub/health_statistics/NCHs/datalinkage/linked_mortality/"
for (i in seq_len(nrow(cycles))) {
  file_name <- paste0("NHANES_", sub(pattern = "-", replacement = "_", x = cycles$cycle[i]),
                      "_MORT_2019_PUBLIC.dat")
  download_if_missing(url = paste0(mortality_base, file_name),
                      destination = file.path(nhanes_dir, file_name))
}
cat("All files in", nhanes_dir, "\n")
