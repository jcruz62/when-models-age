# =============================================================================
# n09_figures.R  (NHANES: descriptive figure for the slides and report)
# Share of each race/ethnicity group in the analysis sample, by cycle
# (unweighted, i.e. who was actually examined).
# Output: outputs/figures/n09_sample_mix.png
# =============================================================================

source(file = here::here("R", "n00_nhanes_setup.R"))

# table() counts people by cycle and group; prop.table(margin = 1) turns each
# row (cycle) into shares that add to 1
mix <- table(cycle = nhanes$cycle, group = nhanes$race_eth) |>
  prop.table(margin = 1) |>
  as.data.frame() |>
  dplyr::rename(share = Freq) |>
  dplyr::mutate(year = cycle_year(cycle_label = as.character(cycle)))

as_percent <- function(v) {
  return(paste0(round(100 * v), "%"))
}

figure_mix <- ggplot2::ggplot(data = mix, mapping = ggplot2::aes(x = factor(year), y = share, fill = group)) +
  ggplot2::geom_col(width = 0.75) +
  ggplot2::scale_fill_manual(values = c("Mexican American" = "#B04A25", "Other Hispanic" = "#E0A47F",
                                        "NH White" = "#C3D3DE", "NH Black" = "#2F6F8F",
                                        "Other incl. Asian" = "#14213D")) +
  ggplot2::scale_y_continuous(labels = as_percent) +
  ggplot2::labs(title = "Who was examined in each NHANES cycle (analysis sample)",
                subtitle = "The Asian oversample starts in 2011-12 ('Other incl. Asian' jumps from 6% to 17%)",
                x = "Cycle (middle year)", y = "Share of sample", fill = NULL) +
  ggplot2::theme_minimal() +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(filename = file.path(path_figures, "n09_sample_mix.png"), plot = figure_mix,
                width = 8, height = 5, dpi = 150)
