# =============================================================================
# n14_diagrams.R  (NHANES: report diagrams drawn in R)
# 1. Participant flow diagram (STROBE style; CONSORT is the trial version):
#    every count comes from the tables n02 saves, so nothing is typed in by hand.
# 2. Study design and monitoring workflow (a fixed diagram, no data).
# Two looks:
#   - paper style for the report: black and white, "n = ..." labels, no title
#     (the title goes in the figure caption), saved as PNG and vector PDF
#   - slide style for the deck: the wide, coloured flow diagram
# Inputs:  outputs/tables/n02_exclusions.csv, outputs/tables/n02_cohort_by_cycle.csv
# Outputs: outputs/figures/n14_participant_flow.png / .pdf   (report, paper style)
#          outputs/figures/n14_workflow.png / .pdf           (report, paper style)
#          outputs/figures/n14_participant_flow_wide.png     (slide style)
# Only needs the two small tables, not nhanes.rds, so it sources 00_setup.R
# (packages, folder paths) rather than n00_nhanes_setup.R.
#
# How the drawings work (ggplot2 as a drawing canvas):
#   - each box is one row of a data frame: centre (x, y), width (w), height (h)
#   - geom_rect() draws the boxes from their corners (x - w/2, x + w/2, ...)
#   - geom_text() writes the labels at the box centres
#   - geom_segment(arrow = ...) draws the arrows between boxes
#   - theme_void() removes the axes, so only the drawing is left
# Python analogue: matplotlib patches.FancyBboxPatch + ax.annotate(arrowprops=...)
# =============================================================================

source(file = here::here("R", "00_setup.R"))

# Paper style: plain black on white
paper_ink <- "black"

# Slide style: colours shared with the deck
colour_ink    <- "#14213D"
colour_muted  <- "#3F4A5A"
colour_accent <- "#2F6F8F"
colour_fill   <- "#FFFDF8"
colour_tint   <- "#E3EDF2"

# ---- Helper: draw a set of boxes ---------------------------------------------
# boxes: data frame with x, y (centre), w, h (size) and label
# box_fill / box_line / line_type: how the boxes look
add_boxes <- function(boxes, box_fill, box_line, line_type, text_size, text_colour,
                      font_face) {
  layers <- list(
    geom_rect(data = boxes,
              mapping = aes(xmin = x - w / 2, xmax = x + w / 2,
                            ymin = y - h / 2, ymax = y + h / 2),
              fill = box_fill, colour = box_line, linetype = line_type,
              linewidth = 0.6),
    geom_text(data = boxes,
              mapping = aes(x = x, y = y, label = label),
              size = text_size, colour = text_colour, fontface = font_face,
              lineheight = 0.95)
  )
  return(layers)
}

# ---- Helper: draw arrows ------------------------------------------------------
# arrows: data frame with x, y (start) and xend, yend (tip)
# arrow_colour: line colour (black for the paper style)
add_arrows <- function(arrows, arrow_colour) {
  layer <- geom_segment(data = arrows,
                        mapping = aes(x = x, y = y, xend = xend, yend = yend),
                        colour = arrow_colour, linewidth = 0.5,
                        arrow = grid::arrow(length = grid::unit(x = 0.12, units = "cm"),
                                            type = "closed"))
  return(layer)
}

# format() with big.mark = "," prints 92062 as "92,062"
with_commas <- function(n) {
  return(format(x = n, big.mark = ",", scientific = FALSE, trim = TRUE))
}

# =============================================================================
# 1. Participant flow diagram
# =============================================================================

exclusions <- read_csv(file = file.path(path_tables, "n02_exclusions.csv"),
                       show_col_types = FALSE)
cohort <- read_csv(file = file.path(path_tables, "n02_cohort_by_cycle.csv"),
                   show_col_types = FALSE)

# Wording for each kept step (left column) and each exclusion (right column),
# keyed by the step names n02 uses
kept_wording <- c(
  "All participants"               = "NHANES participants, 1999-2016",
  "Age 20-79"                      = "Aged 20-79",
  "Examined at the MEC"            = "Examined at the MEC",
  "Not pregnant"                   = "Not pregnant",
  "Eligible for mortality linkage" = "Eligible for mortality linkage",
  "All 43 blood tests present"     = "Analysis sample"
)
excluded_wording <- c(
  "Age 20-79"                      = "aged <20 or >79 years",
  "Examined at the MEC"            = "not examined at the MEC",
  "Not pregnant"                   = "pregnant",
  "Eligible for mortality linkage" = "ineligible for mortality linkage",
  "All 43 blood tests present"     = "missing >=1 of 43 laboratory tests"
)

n_steps <- nrow(exclusions)
step_gap <- 2                      # vertical distance between kept boxes
total_deaths <- sum(cohort$deaths_3y)
death_share <- round(x = 100 * total_deaths / exclusions$remaining[n_steps], digits = 1)

# Left column: one box per kept step, top to bottom (y counts down)
kept_boxes <- data.frame(
  x = 0,
  y = -step_gap * (seq_len(n_steps) - 1),
  w = 4.2,
  h = 0.8,
  label = paste0(kept_wording[exclusions$step], "\n(n = ",
                 with_commas(n = exclusions$remaining), ")")
)
kept_boxes$h <- 1
# The last box also gets the number of deaths, on a third line
kept_boxes$label[n_steps] <- paste0(kept_boxes$label[n_steps], "\n",
                                    with_commas(n = total_deaths),
                                    " deaths within 3 years (", death_share, "%)")
kept_boxes$h[n_steps] <- 1.3

# Right column: one exclusion box halfway between each pair of kept boxes
excluded_rows <- 2:n_steps
excluded_boxes <- data.frame(
  x = 4.9,
  y = -step_gap * (excluded_rows - 1) + step_gap / 2,
  w = 4.8,
  h = 0.8,
  label = paste0("Excluded (n = ", with_commas(n = exclusions$excluded[excluded_rows]),
                 "):\n", excluded_wording[exclusions$step[excluded_rows]])
)

# Bottom row: the time split, with adults and deaths summed over cycles
cohort$period <- dplyr::case_when(
  cohort$cycle %in% c("1999-2000", "2001-2002", "2003-2004", "2005-2006") ~ "Training, 1999-2006",
  cohort$cycle %in% c("2007-2008", "2009-2010")                           ~ "Validation, 2007-2010",
  TRUE                                                                    ~ "Test, 2011-2016"
)
split_counts <- cohort |>
  group_by(period) |>
  summarise(adults = sum(n), deaths = sum(deaths_3y), .groups = "drop")
# Put the three periods in time order
split_counts <- split_counts[match(x = c("Training, 1999-2006", "Validation, 2007-2010",
                                         "Test, 2011-2016"),
                                   table = split_counts$period), ]

split_y <- min(kept_boxes$y) - 2.4
split_boxes <- data.frame(
  x = c(-2.6, 0.6, 3.8),
  y = split_y,
  w = 3,
  h = 1.1,
  label = paste0(split_counts$period, "\n(n = ", with_commas(n = split_counts$adults),
                 "; ", split_counts$deaths, " deaths)")
)
# The slide version keeps the shorter wording
slide_split_labels <- paste0(c("Train 1999-2006", "Validate 2007-2010", "Test 2011-2016"),
                             "\n", with_commas(n = split_counts$adults), " adults, ",
                             split_counts$deaths, " deaths")

# Arrows: down the left column, sideways to each exclusion, and into the split
down_arrows <- data.frame(
  x = 0, xend = 0,
  y = kept_boxes$y[-n_steps] - kept_boxes$h[-n_steps] / 2,
  yend = kept_boxes$y[-1] + kept_boxes$h[-1] / 2
)
side_arrows <- data.frame(
  x = 0, xend = excluded_boxes$x - excluded_boxes$w / 2,
  y = excluded_boxes$y, yend = excluded_boxes$y
)
branch_y <- split_y + 1.05
split_arrows <- data.frame(
  x = split_boxes$x, xend = split_boxes$x,
  y = branch_y, yend = split_y + split_boxes$h / 2
)
# Plain lines (no arrow head) from the last box down to the branch, then across
branch_lines <- data.frame(
  x = c(0, min(split_boxes$x)),
  xend = c(0, max(split_boxes$x)),
  y = c(kept_boxes$y[n_steps] - kept_boxes$h[n_steps] / 2, branch_y),
  yend = c(branch_y, branch_y)
)

# Paper style: every box white with a thin black border, all text black,
# no title (the report's figure caption carries it)
figure_flow <- ggplot() +
  geom_segment(data = branch_lines,
               mapping = aes(x = x, y = y, xend = xend, yend = yend),
               colour = paper_ink, linewidth = 0.5) +
  add_arrows(arrows = down_arrows, arrow_colour = paper_ink) +
  add_arrows(arrows = side_arrows, arrow_colour = paper_ink) +
  add_arrows(arrows = split_arrows, arrow_colour = paper_ink) +
  add_boxes(boxes = kept_boxes, box_fill = "white", box_line = paper_ink,
            line_type = "solid", text_size = 3.3, text_colour = paper_ink,
            font_face = "plain") +
  add_boxes(boxes = excluded_boxes, box_fill = "white", box_line = paper_ink,
            line_type = "solid", text_size = 3.1, text_colour = paper_ink,
            font_face = "plain") +
  add_boxes(boxes = split_boxes, box_fill = "white", box_line = paper_ink,
            line_type = "solid", text_size = 3.1, text_colour = paper_ink,
            font_face = "plain") +
  coord_cartesian(xlim = c(-4.3, 7.5), clip = "off") +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(t = 8, r = 8, b = 8, l = 8))

# Save twice: PNG for the Word/Markdown report, PDF (vector, stays sharp
# when zoomed) for anything typeset
ggsave(filename = file.path(path_figures, "n14_participant_flow.png"), plot = figure_flow,
       width = 7.5, height = 8, dpi = 300)
ggsave(filename = file.path(path_figures, "n14_participant_flow.pdf"), plot = figure_flow,
       width = 7.5, height = 8)

# ---- Wide version for a 16:9 slide ---------------------------------------------
# Same counts, laid out left to right: kept steps in a row, exclusions below the
# arrows between them, and the time split underneath. Shorter wording so the
# text can be large enough to read on a projector.
short_kept <- c("All participants", "Aged 20-79", "Examined (MEC)", "Not pregnant",
                "Linkage eligible", "Final sample")
short_excluded <- c("under 20 or over 79", "no MEC exam", "pregnant",
                    "not linkable", "missing a lab test")
box_step <- 2.45                   # horizontal distance between kept boxes

wide_kept <- data.frame(
  x = box_step * (seq_len(n_steps) - 1),
  y = 0,
  w = 2.1,
  h = 1,
  label = paste0(short_kept, "\n", with_commas(n = exclusions$remaining))
)
wide_excluded <- data.frame(
  x = wide_kept$x[-n_steps] + box_step / 2,
  y = -1.7,
  w = 2.1,
  h = 0.9,
  label = paste0(short_excluded, "\n-", with_commas(n = exclusions$excluded[excluded_rows]))
)
wide_split <- data.frame(
  x = c(5.0, 8.15, 11.3),
  y = -3.6,
  w = 3,
  h = 1,
  label = slide_split_labels
)

wide_right_arrows <- data.frame(
  x = wide_kept$x[-n_steps] + 1.05, xend = wide_kept$x[-1] - 1.05,
  y = 0, yend = 0
)
wide_down_arrows <- data.frame(
  x = wide_excluded$x, xend = wide_excluded$x,
  y = 0, yend = wide_excluded$y + wide_excluded$h / 2
)
wide_branch_y <- -2.75
final_x <- wide_kept$x[n_steps]
wide_split_arrows <- data.frame(
  x = wide_split$x, xend = wide_split$x,
  y = wide_branch_y, yend = wide_split$y + wide_split$h / 2
)
wide_branch_lines <- data.frame(
  x = c(final_x, min(wide_split$x)),
  xend = c(final_x, final_x),
  y = c(-0.5, wide_branch_y),
  yend = c(wide_branch_y, wide_branch_y)
)

figure_flow_wide <- ggplot() +
  geom_segment(data = wide_branch_lines,
               mapping = aes(x = x, y = y, xend = xend, yend = yend),
               colour = colour_muted, linewidth = 0.6) +
  add_arrows(arrows = wide_right_arrows, arrow_colour = colour_muted) +
  add_arrows(arrows = wide_down_arrows, arrow_colour = colour_muted) +
  add_arrows(arrows = wide_split_arrows, arrow_colour = colour_muted) +
  add_boxes(boxes = wide_kept[-n_steps, ], box_fill = colour_fill,
            box_line = colour_muted, line_type = "solid", text_size = 4.6,
            text_colour = colour_ink, font_face = "plain") +
  add_boxes(boxes = wide_kept[n_steps, ], box_fill = colour_tint,
            box_line = colour_accent, line_type = "solid", text_size = 4.6,
            text_colour = colour_ink, font_face = "bold") +
  add_boxes(boxes = wide_excluded, box_fill = "white", box_line = colour_muted,
            line_type = "dashed", text_size = 4.2, text_colour = colour_muted,
            font_face = "plain") +
  add_boxes(boxes = wide_split, box_fill = colour_fill, box_line = colour_muted,
            line_type = "solid", text_size = 4.4, text_colour = colour_ink,
            font_face = "plain") +
  coord_cartesian(xlim = c(-1.1, 13.4), ylim = c(-4.2, 0.6)) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(t = 6, r = 6, b = 6, l = 6))

ggsave(filename = file.path(path_figures, "n14_participant_flow_wide.png"),
       plot = figure_flow_wide, width = 13.3, height = 4.6, dpi = 150)

# =============================================================================
# 2. Study design and monitoring workflow
# =============================================================================

design_boxes <- data.frame(
  x = c(0, 3.4, 6.8),
  y = 3,
  w = 3,
  h = 1.1,
  label = c("Training, 1999-2006\nfit transforms, lasso, CV",
            "Validation, 2007-2010\nchoose model, harm cutoff",
            "Test, 2011-2016\nscored once, choices locked")
)
monitor_boxes <- data.frame(
  x = c(-0.3, 2.2, 4.7),
  y = 1,
  w = 2.2,
  h = 1.1,
  label = c("New cycle\nblood tests only",
            "Input alarm\nmedian KS D high?",
            "Output check\nrisks shifted?")
)
fix_box <- data.frame(x = 7.2, y = 1, w = 2.2, h = 1.1,
                      label = "Check and fix\ncalibration, labs")
outcome_boxes <- data.frame(
  x = c(2.2, 4.7),
  y = -0.6,
  w = 2.2,
  h = 0.7,
  label = c("No action", "Misleading alert")
)

workflow_arrows <- data.frame(
  x    = c(1.5, 4.9, 0.8, 3.3, 5.8, 2.2, 4.7),
  xend = c(1.9, 5.3, 1.1, 3.6, 6.1, 2.2, 4.7),
  y    = c(3, 3, 1, 1, 1, 0.45, 0.45),
  yend = c(3, 3, 1, 1, 1, -0.25, -0.25)
)
# "yes" sits centred above the short arrows; "no" sits just right of the drops
yes_words <- data.frame(x = c(3.45, 5.95), y = c(1.3, 1.3), label = c("yes", "yes"))
no_words <- data.frame(x = c(2.32, 4.82), y = c(0.1, 0.1), label = c("no", "no"))

# Paper style, like the flow diagram: white boxes, black lines and text, no title
figure_workflow <- ggplot() +
  add_arrows(arrows = workflow_arrows, arrow_colour = paper_ink) +
  add_boxes(boxes = design_boxes, box_fill = "white", box_line = paper_ink,
            line_type = "solid", text_size = 3.2, text_colour = paper_ink,
            font_face = "plain") +
  add_boxes(boxes = monitor_boxes, box_fill = "white", box_line = paper_ink,
            line_type = "solid", text_size = 3.2, text_colour = paper_ink,
            font_face = "plain") +
  add_boxes(boxes = fix_box, box_fill = "white", box_line = paper_ink,
            line_type = "solid", text_size = 3.2, text_colour = paper_ink,
            font_face = "plain") +
  add_boxes(boxes = outcome_boxes, box_fill = "white", box_line = paper_ink,
            line_type = "solid", text_size = 3.2, text_colour = paper_ink,
            font_face = "plain") +
  geom_text(data = yes_words, mapping = aes(x = x, y = y, label = label),
            size = 2.8, colour = paper_ink, hjust = 0.5) +
  geom_text(data = no_words, mapping = aes(x = x, y = y, label = label),
            size = 2.8, colour = paper_ink, hjust = 0) +
  annotate(geom = "text", x = -1.4, y = 1.95, label = "Monitoring of each later cycle",
           hjust = 0, size = 3.1, colour = paper_ink, fontface = "italic") +
  coord_cartesian(xlim = c(-1.5, 8.4), clip = "off") +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(t = 8, r = 8, b = 8, l = 8))

ggsave(filename = file.path(path_figures, "n14_workflow.png"), plot = figure_workflow,
       width = 9, height = 4, dpi = 300)
ggsave(filename = file.path(path_figures, "n14_workflow.pdf"), plot = figure_workflow,
       width = 9, height = 4)

cat("Saved n14_participant_flow (.png, .pdf), n14_participant_flow_wide.png and n14_workflow (.png, .pdf)\n")
