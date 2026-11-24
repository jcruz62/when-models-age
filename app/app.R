# =============================================================================
# app/app.R  -- "When Models Age" interactive explorer (R Shiny)
#
# How to run (from the project folder, after the n01-n11 scripts have run):
#   shiny::runApp(appDir = "app")
#
# Tabs
#   1. Timeline        - did the model get worse? (AUC and O/E by cycle)
#   2. Alarms          - which alarm rang, and was it right? (confusion matrix)
#   3. Why             - which blood tests shifted, and what that did to risk
#   4. Fixes           - recalibration, retraining, lab correction
#   5. Time to failure - how long a model stays reliable (Kaplan-Meier)
#   6. Try it          - break a blood test yourself and watch both alarms
#
# Tabs 1-5 only read the saved tables in outputs/tables/.
# Tab 6 re-scores real NHANES adults live with the locked training lasso.
# =============================================================================

# ---- Setup -----------------------------------------------------------------------
# n00 loads the packages, the NHANES cohort (`nhanes`) and the helper functions
# (predict_risk(), auc_of(), observed_expected(), median_ks_d(), ...)
source(file = here::here("R", "n00_nhanes_setup.R"))

for (package_name in c("shiny", "bslib")) {
  if (!requireNamespace(package_name, quietly = TRUE)) {
    install.packages(pkgs = package_name)
  }
  library(package = package_name, character.only = TRUE)
}

bundle_path <- here::here("data", "processed", "app_bundle.rds")
if (!file.exists(bundle_path)) {
  stop("Run R/n11_app_bundle.R first: it saves the model the 'Try it' tab uses.")
}
bundle <- readRDS(file = bundle_path)

read_table <- function(name) {
  path <- here::here("outputs", "tables", paste0(name, ".csv"))
  return(read_csv(file = path, show_col_types = FALSE))
}

final_test <- read_table(name = "n04_final_test")
monitoring <- read_table(name = "n04_monitoring")
marker_drift <- read_table(name = "n03_marker_drift")
score_shift <- read_table(name = "n05_score_shift")
counterfactual <- read_table(name = "n05_counterfactual")
cohort <- read_table(name = "n02_cohort_by_cycle")
fixes <- read_table(name = "n07_fixes")
survival_df <- read_table(name = "n08_survival")

LATER_CYCLES <- c(VALIDATE_CYCLES, TEST_CYCLES)

# Harm cutoff: mean lasso validation AUC minus 0.05 (locked in n04)
lasso_validation <- final_test |>
  filter(model == "lasso", period == "validate")
HARM_CUTOFF <- mean(lasso_validation$auc) - 0.05

# A cycle "failed" if the lasso was harmful OR miscalibrated
monitoring <- monitoring |>
  mutate(failed = harmful | miscalibrated,
         year = cycle_year(cycle_label = cycle))

ALARM_RULES <- c(
  "Input alarm (blood tests)" = "drift_alarm",
  "Demographic-adjusted input alarm" = "adjusted_alarm",
  "Output check (risk scores)" = "output_alarm",
  "Two-step alert (input AND output)" = "two_step_alert"
)

FIX_LABELS <- c(
  none = "No fix",
  lab_correction = "Undo lab shifts (no labels needed)",
  recal_intercept = "Recalibrate intercept",
  recal_slope = "Recalibrate intercept + slope",
  retrain_all = "Retrain on all earlier cycles",
  retrain_recent = "Retrain on last 2 cycles"
)

theme_app <- theme_minimal(base_size = 14)

# Axis labels: 0.25 -> "25%"
as_percent <- function(v) {
  return(paste0(round(100 * v), "%"))
}
# Small risks need more digits: 0.0123 -> "1.2%"
as_risk_percent <- function(v) {
  return(paste0(signif(100 * v, 2), "%"))
}

# ---- User interface --------------------------------------------------------------
ui <- page_navbar(
  title = "When Models Age",
  theme = bs_theme(version = 5, primary = "#2F6F8F"),

  # 1. Timeline ---------------------------------------------------------------------
  nav_panel(
    title = "Timeline",
    layout_sidebar(
      sidebar = sidebar(
        checkboxGroupInput(inputId = "timeline_models", label = "Models",
                           choices = c("lasso", "forest", "tree", "knn"),
                           selected = c("lasso", "forest")),
        p("Trained on 1999-2006. Validation 2007-2010 set the harm cutoff.",
          "Test 2011-2016 was scored once, after every choice was locked.")
      ),
      card(card_header("Ranking: AUC by cycle (dashed line = harm cutoff)"),
           plotOutput(outputId = "auc_plot", height = "320px")),
      card(card_header("Calibration: observed / expected deaths (lasso; band = 0.8-1.25)"),
           plotOutput(outputId = "oe_plot", height = "260px"))
    )
  ),

  # 2. Alarms -----------------------------------------------------------------------
  nav_panel(
    title = "Alarms",
    layout_sidebar(
      sidebar = sidebar(
        radioButtons(inputId = "alarm_rule", label = "Alarm rule",
                     choices = ALARM_RULES, selected = "drift_alarm"),
        p("A cycle failed if the lasso was harmful (AUC below the cutoff)",
          "or miscalibrated (O/E outside 0.8-1.25).")
      ),
      layout_columns(
        col_widths = c(5, 7),
        card(card_header("The alarm as a diagnostic test of model failure"),
             tableOutput(outputId = "alarm_confusion"),
             uiOutput(outputId = "alarm_summary")),
        card(card_header("Drift / no-drift threshold (above 1 = alarm rings)"),
             plotOutput(outputId = "alarm_plot", height = "300px"))
      ),
      card(card_header("Cycle by cycle"), tableOutput(outputId = "alarm_table"))
    )
  ),

  # 3. Why --------------------------------------------------------------------------
  nav_panel(
    title = "Why",
    layout_sidebar(
      sidebar = sidebar(
        selectInput(inputId = "why_cycle", label = "Cycle",
                    choices = LATER_CYCLES, selected = "2013-2014")
      ),
      layout_columns(
        col_widths = c(6, 6),
        card(card_header("Blood tests that shifted most (KS D, demographics removed)"),
             plotOutput(outputId = "marker_plot", height = "320px")),
        card(card_header("What each shift did to predicted risk (log-odds)"),
             plotOutput(outputId = "shift_plot", height = "320px"))
      ),
      layout_columns(
        col_widths = c(6, 6),
        card(card_header("What-if: change who was sampled, or undo lab shifts"),
             tableOutput(outputId = "counterfactual_table")),
        card(card_header("Who was sampled: race/ethnicity mix by cycle"),
             plotOutput(outputId = "mix_plot", height = "240px"))
      )
    )
  ),

  # 4. Fixes ------------------------------------------------------------------------
  nav_panel(
    title = "Fixes",
    layout_sidebar(
      sidebar = sidebar(
        checkboxGroupInput(inputId = "fix_methods", label = "Fixes to show",
                           choices = stats::setNames(object = names(FIX_LABELS), nm = FIX_LABELS),
                           selected = c("none", "recal_intercept", "retrain_all", "lab_correction")),
        p("Only the lab correction works without knowing who died.",
          "The others need last cycle's deaths, which take about 3 years to observe.")
      ),
      card(card_header("Observed / expected deaths after each fix (band = acceptable)"),
           plotOutput(outputId = "fix_plot", height = "340px")),
      card(card_header("AUC after each fix"), tableOutput(outputId = "fix_table"))
    )
  ),

  # 5. Time to failure --------------------------------------------------------------
  nav_panel(
    title = "Time to failure",
    layout_sidebar(
      sidebar = sidebar(
        radioButtons(inputId = "km_event", label = "Count as failure",
                     choices = c("Either problem" = "failed", "Harmful (AUC)" = "harmful",
                                 "Miscalibrated (O/E)" = "miscalibrated"),
                     selected = "failed"),
        p("Seven lasso models, each trained on data up to a different cycle,",
          "followed like a cohort until they first failed.")
      ),
      card(card_header("Kaplan-Meier: share of models still reliable"),
           plotOutput(outputId = "km_plot", height = "360px")),
      uiOutput(outputId = "km_summary")
    )
  ),

  # 6. Try it -----------------------------------------------------------------------
  nav_panel(
    title = "Try it",
    layout_sidebar(
      sidebar = sidebar(
        width = 320,
        selectInput(inputId = "try_cycle", label = "Cycle to score",
                    choices = LATER_CYCLES, selected = "2015-2016"),
        selectInput(inputId = "try_marker", label = "Blood test that goes wrong",
                    choices = c("All 43 tests (new lab machines)" = "all", BIOMARKERS),
                    selected = "rdw"),
        sliderInput(inputId = "try_error", label = "Measurement error: reads this % high",
                    min = -50, max = 300, value = 0, step = 5, post = "%"),
        actionButton(inputId = "try_units", label = "Unit mix-up (x10)"),
        actionButton(inputId = "try_reset", label = "Reset"),
        p(style = "margin-top: 1rem;",
          "Real adults from this cycle are re-scored by the locked training lasso,",
          "with the error added to their lab values.")
      ),
      layout_columns(
        col_widths = c(3, 3, 3, 3),
        value_box(title = "AUC (ranking)", value = textOutput(outputId = "try_auc"),
                  p(textOutput(outputId = "try_auc_note"))),
        value_box(title = "Observed / expected", value = textOutput(outputId = "try_oe"),
                  p(textOutput(outputId = "try_oe_note"))),
        value_box(title = "Input alarm", value = textOutput(outputId = "try_input"),
                  p(textOutput(outputId = "try_input_note"))),
        value_box(title = "Output check", value = textOutput(outputId = "try_output"),
                  p(textOutput(outputId = "try_output_note")))
      ),
      card(card_body(uiOutput(outputId = "try_verdict"))),
      card(card_header("Predicted 3-year risk: training years vs this cycle"),
           plotOutput(outputId = "try_plot", height = "280px"))
    )
  )
)

# ---- Server ----------------------------------------------------------------------
server <- function(input, output, session) {

  # 1. Timeline ---------------------------------------------------------------------
  output$auc_plot <- renderPlot({
    plot_data <- final_test |>
      filter(model %in% input$timeline_models) |>
      mutate(year = cycle_year(cycle_label = cycle))
    ggplot(data = plot_data, mapping = aes(x = year, y = auc, colour = model)) +
      annotate(geom = "rect", xmin = 2011, xmax = Inf, ymin = -Inf, ymax = Inf, alpha = 0.08) +
      geom_hline(yintercept = HARM_CUTOFF, linetype = "dashed") +
      geom_errorbar(mapping = aes(ymin = auc_low, ymax = auc_high), width = 0.3) +
      geom_line(linewidth = 1) +
      geom_point(size = 2.5) +
      labs(x = "Cycle (middle year)", y = "AUC", colour = "Model") +
      theme_app
  })

  output$oe_plot <- renderPlot({
    plot_data <- final_test |>
      filter(model == "lasso") |>
      mutate(year = cycle_year(cycle_label = cycle))
    ggplot(data = plot_data, mapping = aes(x = year, y = observed_expected)) +
      annotate(geom = "rect", xmin = -Inf, xmax = Inf, ymin = 0.8, ymax = 1.25, alpha = 0.12, fill = "#2F6F8F") +
      geom_hline(yintercept = 1, linetype = "dashed") +
      geom_line(linewidth = 1, colour = "#2F6F8F") +
      geom_point(size = 3, colour = "#2F6F8F") +
      expand_limits(y = c(0.6, 1.4)) +
      labs(x = "Cycle (middle year)", y = "Observed / expected") +
      theme_app
  })

  # 2. Alarms -----------------------------------------------------------------------
  output$alarm_confusion <- renderTable({
    fired <- monitoring[[input$alarm_rule]]
    failed <- monitoring$failed
    data.frame(
      ` ` = c("Alarm rang", "Alarm quiet"),
      `Model failed` = c(sum(fired & failed), sum(!fired & failed)),
      `Model fine` = c(sum(fired & !failed), sum(!fired & !failed)),
      check.names = FALSE
    )
  }, striped = TRUE)

  output$alarm_summary <- renderUI({
    fired <- monitoring[[input$alarm_rule]]
    failed <- monitoring$failed
    sensitivity <- paste0(sum(fired & failed), "/", sum(failed))
    specificity <- paste0(sum(!fired & !failed), "/", sum(!failed))
    p(strong("Sensitivity "), sensitivity, " (failures caught)", br(),
      strong("Specificity "), specificity, " (fine cycles left alone)")
  })

  output$alarm_plot <- renderPlot({
    plot_data <- monitoring |>
      mutate(`Input (blood tests)` = raw_d / raw_threshold,
             `Output (risk scores)` = risk_d / risk_threshold) |>
      select(cycle, failed, `Input (blood tests)`, `Output (risk scores)`) |>
      tidyr::pivot_longer(cols = c(`Input (blood tests)`, `Output (risk scores)`),
                          names_to = "check", values_to = "ratio") |>
      mutate(status = if_else(condition = failed, true = "Model failed", false = "Model fine"))
    ggplot(data = plot_data, mapping = aes(x = cycle, y = ratio, fill = check)) +
      geom_col(position = "dodge") +
      geom_hline(yintercept = 1, linetype = "dashed") +
      facet_grid(cols = vars(status), scales = "free_x", space = "free_x") +
      scale_fill_manual(values = c("#C3D3DE", "#2F6F8F")) +
      labs(x = NULL, y = "Drift / threshold", fill = NULL) +
      theme_app +
      theme(legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))
  })

  output$alarm_table <- renderTable({
    monitoring |>
      mutate(AUC = round(lasso_auc, 3),
             `O/E` = round(observed_death_rate / mean_predicted_risk, 2),
             `Model status` = if_else(condition = failed, true = "Failed", false = "Fine"),
             `Input alarm` = if_else(condition = drift_alarm, true = "Rang", false = "-"),
             `Output check` = if_else(condition = output_alarm, true = "Rang", false = "-"),
             `Two-step` = if_else(condition = two_step_alert, true = "Rang", false = "-")) |>
      select(Cycle = cycle, Period = period, AUC, `O/E`, `Model status`,
             `Input alarm`, `Output check`, `Two-step`)
  }, striped = TRUE)

  # 3. Why --------------------------------------------------------------------------
  output$marker_plot <- renderPlot({
    plot_data <- marker_drift |>
      filter(cycle == input$why_cycle) |>
      arrange(desc(adjusted_d)) |>
      head(n = 10) |>
      mutate(marker = factor(x = marker, levels = rev(marker)))
    ggplot(data = plot_data, mapping = aes(x = adjusted_d, y = marker)) +
      geom_col(fill = "#2F6F8F") +
      labs(x = "KS D (0 = same distribution as training)", y = NULL) +
      theme_app
  })

  output$shift_plot <- renderPlot({
    plot_data <- score_shift |>
      filter(cycle == input$why_cycle) |>
      arrange(desc(abs(contribution))) |>
      head(n = 10) |>
      mutate(predictor = factor(x = predictor, levels = rev(predictor)),
             direction = if_else(condition = contribution > 0,
                                 true = "Raised predicted risk", false = "Lowered predicted risk"))
    ggplot(data = plot_data, mapping = aes(x = contribution, y = predictor, fill = direction)) +
      geom_col() +
      geom_vline(xintercept = 0) +
      scale_fill_manual(values = c("Raised predicted risk" = "#B5473A", "Lowered predicted risk" = "#2F6F8F")) +
      labs(x = "Change in log-odds of death", y = NULL, fill = NULL) +
      theme_app +
      theme(legend.position = "bottom")
  })

  output$counterfactual_table <- renderTable({
    row <- counterfactual |>
      filter(cycle == input$why_cycle)
    data.frame(
      Scenario = c("As observed", "Re-weighted to the training sample mix", "Lab shifts undone"),
      AUC = round(c(row$auc_as_observed, row$auc_training_mix, row$auc_labs_corrected), 3),
      `O/E` = round(c(row$oe_as_observed, row$oe_training_mix, row$oe_labs_corrected), 2),
      check.names = FALSE
    )
  }, striped = TRUE)

  output$mix_plot <- renderPlot({
    plot_data <- cohort |>
      mutate(year = cycle_year(cycle_label = cycle)) |>
      select(year, `Mexican American` = share_mexican_american, `NH Black` = share_nh_black,
             `Other incl. Asian` = share_other_incl_asian) |>
      tidyr::pivot_longer(cols = -year, names_to = "group", values_to = "share")
    ggplot(data = plot_data, mapping = aes(x = year, y = share, colour = group)) +
      geom_line(linewidth = 1) +
      geom_point(size = 2) +
      scale_y_continuous(labels = as_percent) +
      labs(x = "Cycle (middle year)", y = "Share of sample", colour = NULL) +
      theme_app +
      theme(legend.position = "bottom")
  })

  # 4. Fixes ------------------------------------------------------------------------
  output$fix_plot <- renderPlot({
    plot_data <- fixes |>
      filter(method %in% input$fix_methods) |>
      mutate(year = cycle_year(cycle_label = cycle),
             fix = FIX_LABELS[method])
    ggplot(data = plot_data, mapping = aes(x = year, y = observed_expected, colour = fix)) +
      annotate(geom = "rect", xmin = -Inf, xmax = Inf, ymin = 0.8, ymax = 1.25, alpha = 0.12, fill = "#2F6F8F") +
      geom_hline(yintercept = 1, linetype = "dashed") +
      geom_line(linewidth = 1) +
      geom_point(size = 3) +
      expand_limits(y = c(0.6, 1.4)) +
      labs(x = "Test cycle (middle year)", y = "Observed / expected", colour = NULL) +
      theme_app +
      theme(legend.position = "bottom") +
      guides(colour = guide_legend(nrow = 2))
  })

  output$fix_table <- renderTable({
    fixes |>
      filter(method %in% input$fix_methods) |>
      mutate(Fix = FIX_LABELS[method], AUC = round(auc, 3)) |>
      select(Fix, cycle, AUC) |>
      tidyr::pivot_wider(names_from = cycle, values_from = AUC)
  }, striped = TRUE)

  # 5. Time to failure --------------------------------------------------------------
  km_fit <- reactive({
    event_rows <- survival_df |>
      filter(event_type == input$km_event)
    survival::survfit(formula = survival::Surv(time = years, event = event) ~ 1, data = event_rows)
  })

  output$km_plot <- renderPlot({
    fit <- km_fit()
    # A step curve starting at 100% reliable at year 0
    plot_data <- data.frame(years = c(0, fit$time), still_reliable = c(1, fit$surv))
    ggplot(data = plot_data, mapping = aes(x = years, y = still_reliable)) +
      geom_step(linewidth = 1.2, colour = "#2F6F8F") +
      geom_point(size = 2, colour = "#2F6F8F") +
      scale_y_continuous(limits = c(0, 1), labels = as_percent) +
      labs(x = "Years since end of training", y = "Models still reliable") +
      theme_app
  })

  output$km_summary <- renderUI({
    fit <- km_fit()
    at_years <- summary(object = fit, times = c(4, 6), extend = TRUE)
    # n.risk = how many models were still being followed at each drop
    last_drop <- length(fit$time)
    p(strong("Still reliable after 4 years: "), paste0(round(100 * at_years$surv[1]), "%"), br(),
      strong("After 6 years: "), paste0(round(100 * at_years$surv[2]), "%"), br(),
      paste0("Only ", fit$n.risk[last_drop], " model(s) were followed to ", fit$time[last_drop],
             " years, so the end of the curve is very uncertain."))
  })

  # 6. Try it -----------------------------------------------------------------------
  observeEvent(eventExpr = input$try_units, handlerExpr = {
    # x10 = 900% too high, the slider's maximum is 300%, so this sets it directly
    updateSliderInput(session = session, inputId = "try_error", max = 900, value = 900)
  })
  observeEvent(eventExpr = input$try_reset, handlerExpr = {
    updateSliderInput(session = session, inputId = "try_error", max = 300, value = 0)
  })

  # debounce() waits until the slider stops moving for 300 ms before re-scoring
  error_percent <- debounce(r = reactive(input$try_error), millis = 300)

  try_result <- reactive({
    rows <- nhanes[nhanes$cycle == input$try_cycle, ]
    multiplier <- 1 + error_percent() / 100

    # Add the measurement error to the raw lab values
    if (input$try_marker == "all") {
      for (marker in BIOMARKERS) {
        rows[[marker]] <- rows[[marker]] * multiplier
      }
    } else {
      rows[[input$try_marker]] <- rows[[input$try_marker]] * multiplier
    }

    risk <- predict_risk(fit = bundle$lasso_fit, new_rows = rows)
    new_x <- transform_predictors(data = rows)[, BIOMARKERS]

    # Thresholds depend only on the cycle's size, so the locked ones from n04 apply
    cycle_monitoring <- monitoring |>
      filter(cycle == input$try_cycle)

    input_d <- median_ks_d(reference_x = bundle$train_x, new_x = new_x)
    output_d <- median_ks_d(reference_x = bundle$train_risk, new_x = matrix(data = risk, ncol = 1))

    if (input$try_marker == "all") {
      marker_d <- NA_real_
    } else {
      marker_ks <- suppressWarnings(ks.test(x = bundle$train_x[, input$try_marker],
                                            y = new_x[, input$try_marker], exact = FALSE))
      marker_d <- unname(marker_ks$statistic)
    }

    auc <- auc_of(outcome = rows$death_3y, risk = risk)
    oe <- observed_expected(outcome = rows$death_3y, risk = risk)

    list(
      risk = risk,
      auc = auc,
      oe = oe,
      harmful = auc < HARM_CUTOFF,
      miscalibrated = oe < 0.8 | oe > 1.25,
      input_d = input_d,
      input_threshold = cycle_monitoring$raw_threshold,
      input_alarm = input_d > cycle_monitoring$raw_threshold,
      output_d = output_d,
      output_threshold = cycle_monitoring$risk_threshold,
      output_alarm = output_d > cycle_monitoring$risk_threshold,
      marker_d = marker_d
    )
  })

  output$try_auc <- renderText({
    sprintf(fmt = "%.3f", try_result()$auc)
  })
  output$try_auc_note <- renderText({
    if (try_result()$harmful) {
      paste0("Below the harm cutoff (", round(HARM_CUTOFF, 3), ")")
    } else {
      paste0("Above the harm cutoff (", round(HARM_CUTOFF, 3), ")")
    }
  })
  output$try_oe <- renderText({
    sprintf(fmt = "%.2f", try_result()$oe)
  })
  output$try_oe_note <- renderText({
    if (try_result()$miscalibrated) {
      "Outside 0.8-1.25: miscalibrated"
    } else {
      "Inside 0.8-1.25"
    }
  })
  output$try_input <- renderText({
    if (try_result()$input_alarm) {
      "Ringing"
    } else {
      "Quiet"
    }
  })
  output$try_input_note <- renderText({
    result <- try_result()
    paste0("Median D ", round(result$input_d, 3), " vs threshold ", round(result$input_threshold, 3))
  })
  output$try_output <- renderText({
    if (try_result()$output_alarm) {
      "Ringing"
    } else {
      "Quiet"
    }
  })
  output$try_output_note <- renderText({
    result <- try_result()
    paste0("D ", round(result$output_d, 3), " vs threshold ", round(result$output_threshold, 3))
  })

  output$try_verdict <- renderUI({
    result <- try_result()
    failed <- result$harmful | result$miscalibrated
    any_alarm <- result$input_alarm | result$output_alarm

    if (failed & result$output_alarm) {
      verdict <- "The model failed, and the output check caught it."
    } else if (failed & !any_alarm) {
      verdict <- "The model failed, but neither alarm caught it."
    } else if (failed) {
      verdict <- "The model failed. Only the input alarm rang."
    } else if (result$input_alarm & !result$output_alarm) {
      verdict <- "False alarm: the blood tests changed, but the model still works. Only the input alarm rang."
    } else if (any_alarm) {
      verdict <- "An alarm rang, but the model still works."
    } else {
      verdict <- "The model works and both alarms are quiet."
    }

    notes <- list()
    if (error_percent() == 0 & result$input_alarm) {
      notes[[length(notes) + 1]] <- p(
        "With no added error the input alarm already rings: real blood tests in",
        "every later cycle differ from 1999-2006 (new lab machines, a different sample)."
      )
    }
    if (error_percent() != 0 & input$try_marker != "all") {
      notes[[length(notes) + 1]] <- p(paste0(
        input$try_marker, " now differs from training by D = ", round(result$marker_d, 2),
        ". The input alarm takes the median of all 43 tests, so one broken test",
        " barely moves it, even when that test is badly off."
      ))
    }
    tagList(h4(verdict), notes)
  })

  output$try_plot <- renderPlot({
    result <- try_result()
    training_label <- "Training years (1999-2006)"
    cycle_label <- paste0(input$try_cycle, " with the error")
    plot_data <- rbind(
      data.frame(group = training_label, risk = as.vector(bundle$train_risk)),
      data.frame(group = cycle_label, risk = result$risk)
    )
    # Named colours: training in light grey-blue, the scored cycle in dark blue
    fill_colours <- stats::setNames(object = c("#C3D3DE", "#2F6F8F"), nm = c(training_label, cycle_label))
    ggplot(data = plot_data, mapping = aes(x = risk, fill = group)) +
      geom_density(alpha = 0.55, colour = NA) +
      scale_x_log10(labels = as_risk_percent) +
      scale_fill_manual(values = fill_colours, breaks = c(training_label, cycle_label)) +
      labs(x = "Predicted 3-year risk of death (log scale)", y = NULL, fill = NULL) +
      theme_app +
      theme(legend.position = "bottom", axis.text.y = element_blank())
  })
}

shinyApp(ui = ui, server = server)
