# Raw data

These files are not tracked by git, because the folder gets large (about 100 MB).

## Download

Run `R/n01_download_nhanes.R`. It saves everything into `data/raw/nhanes/`:

- **NHANES tables** for each of the 9 cycles (1999–2000 to 2015–2016), from https://wwwn.cdc.gov/nchs/nhanes/:
  demographics (`DEMO`), standard biochemistry (`BIOPRO` and earlier names), complete blood count (`CBC` and earlier names), body measures (`BMX`) and C-reactive protein (`CRP` / `HSCRP`).
- **Mortality files**: `NHANES_<cycle>_MORT_2019_PUBLIC.dat`, from the NCHS 2019 public-use Linked Mortality Files (https://www.cdc.gov/nchs/data-linkage/mortality-public.htm).

Treat these files as read-only. All cleaning happens in `R/n02_build_nhanes.R`.

## Notes

- The public mortality files slightly perturb follow-up time for some records (never vital status).
- The newer 2022 linkage is restricted to research data centers, so this project uses the 2019 files.
