# State-specific elasticity sensitivity and selected-state revenue figures.
# Run: Rscript 02_code/tax-model/07_uncertainty_analysis.R

source("/Users/wangmengyao/Desktop/Github/tax-modeling/02_code/tax-model/05_projection_core.R", local = TRUE)
use_packages(c("ggplot2", "gridExtra", "scales"))

# --- User settings ------------------------------------------------------
# Edit this vector to choose the states to run.
states_to_run <- c("KY", "PA", "OK")
sensitivity_states <- c("KY", "PA")
out_dir <- file.path(data_output_dir, "uncertainty_analysis")
policy_years <- policy_year_default:(policy_year_default + 4L)
checkpoint_every <- 5L

states <- states[match(states_to_run, states$state_abbr), , drop = FALSE]
elasticity_inputs <- list(
  initiation = init_elasticities,
  cessation = cess_elasticities,
  intensity_18_54 = intensity_elasticities[intensity_elasticities$age %in% 18:54, ],
  intensity_55_plus = intensity_elasticities[intensity_elasticities$age >= 55, ]
)
parameter_ages <- list(initiation = 18:25, cessation = 26:99,
                       intensity_18_54 = 18:54, intensity_55_plus = 55:99)
parameters <- do.call(rbind, lapply(names(elasticity_inputs), function(name) {
  x <- unique(elasticity_inputs[[name]][
    elasticity_inputs[[name]]$age %in% parameter_ages[[name]],
    c("estimate", "ci_min", "ci_max")])
  data.frame(parameter = name, x[1, , drop = FALSE], row.names = NULL)
}))

# Main estimate plus lower/upper CI endpoints. Both age-specific intensity
# estimates move together so intensity is represented by one sensitivity row.
main_job <- data.frame(analysis = "main", job = "main", draw = 0L,
  initiation = parameters$estimate[parameters$parameter == "initiation"],
  cessation = parameters$estimate[parameters$parameter == "cessation"],
  intensity_18_54 = parameters$estimate[parameters$parameter == "intensity_18_54"],
  intensity_55_plus = parameters$estimate[parameters$parameter == "intensity_55_plus"])
jobs <- main_job
for (name in c("initiation", "cessation", "intensity")) for (bound in c("lower", "upper")) {
  job <- main_job
  job$analysis <- "sensitivity"
  job$job <- paste(name, bound, sep = "_")
  bound_name <- if (bound == "lower") "ci_min" else "ci_max"
  if (name == "intensity") {
    job$intensity_18_54 <- parameters[[bound_name]][parameters$parameter == "intensity_18_54"]
    job$intensity_55_plus <- parameters[[bound_name]][parameters$parameter == "intensity_55_plus"]
  } else {
    job[[name]] <- parameters[[bound_name]][parameters$parameter == name]
  }
  jobs <- rbind(jobs, job)
}

coefficient_vectors <- function(job) {
  x <- list(initiation = init_elasticities$estimate,
            cessation = cess_elasticities$estimate,
            intensity = intensity_elasticities$estimate)
  x$initiation[parameter_ages$initiation + 1L] <- job$initiation[1]
  x$cessation[parameter_ages$cessation + 1L] <- job$cessation[1]
  x$intensity[parameter_ages$intensity_18_54 + 1L] <- job$intensity_18_54[1]
  x$intensity[parameter_ages$intensity_55_plus + 1L] <- job$intensity_55_plus[1]
  x
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
checkpoint_dir <- file.path(out_dir, "checkpoints_state_grouped_plot")
dir.create(checkpoint_dir, showWarnings = FALSE)

summarise_projection <- function(annual, state, job) {
  annual <- annual[annual$Calendar_Year %in% policy_years, ]
  baseline <- annual[annual$scenario == "baseline", ]
  policy <- annual[annual$scenario != "baseline", ]
  idx <- match(policy$Calendar_Year, baseline$Calendar_Year)
  policy$gain <- policy$state_revenue_model_scaled - baseline$state_revenue_model_scaled[idx]
  do.call(rbind, lapply(split(policy, policy$scenario), function(x) {
    data.frame(state_abbr = state, analysis = job$analysis, job = job$job,
      scenario = x$scenario[1], tax_increase_dollar = x$tax_increase_dollar[1],
      cumulative_gain = sum(x$gain),
      cumulative_gain_per_capita = sum(x$gain / x$population))
  }))
}

state_results <- vector("list", nrow(states))
for (s in seq_len(nrow(states))) {
  state <- states$state_abbr[s]
  path <- file.path(checkpoint_dir, paste0(state, ".rds"))
  saved <- if (file.exists(path)) readRDS(path) else
    list(completed = character(), results = list())
  pending <- which(!jobs$job %in% saved$completed)
  for (j in pending) {
    job <- jobs[j, ]
    coefficients <- coefficient_vectors(job)
    message(sprintf("[%s %d/%d] %s", state, j, nrow(jobs), job$job))
    result <- lapply(tax_increases, function(tax) {
      projection <- project_state(state, states$state_fips[s], tax,
        init_elasticities = coefficients$initiation,
        cess_elasticities = coefficients$cessation,
        intensity_elasticities = coefficients$intensity)
      summarise_projection(projection$annual_summary, state, job)
    })
    saved$results[[job$job]] <- do.call(rbind, result)
    saved$completed <- c(saved$completed, job$job)
    if (j %% checkpoint_every == 0L || j == tail(pending, 1L)) {
      tmp <- paste0(path, ".tmp")
      saveRDS(saved, tmp)
      file.rename(tmp, path)
    }
  }
  state_results[[s]] <- do.call(rbind, saved$results[jobs$job])
  rm(saved)
  gc(verbose = FALSE)
}
results <- do.call(rbind, state_results)
main <- results[results$analysis == "main", ]
sensitivity <- results[results$analysis == "sensitivity", ]
reference_keys <- c("state_abbr", "scenario", "tax_increase_dollar")
reference <- main[, c(reference_keys, "cumulative_gain")]
names(reference)[4] <- "main_gain"
sensitivity <- merge(sensitivity, reference, by = reference_keys, all.x = TRUE, sort = FALSE)
sensitivity$change_millions <- (sensitivity$cumulative_gain - sensitivity$main_gain) / 1e6
sensitivity$parameter <- sub("_(lower|upper)$", "", sensitivity$job)
sensitivity$bound <- sub("^.*_", "", sensitivity$job)

# --- One sensitivity figure per selected state -------------------------
lower_color <- "#28517C"
upper_color <- "#BF6244"
parameter_labels <- c(initiation = "Initiation", cessation = "Cessation",
  intensity = "Intensity")
parameter_order <- names(parameter_labels)
scenario_labels <- c(model_noinf = "Index = 1", model_inf = "Index = 0")

for (state in sensitivity_states) {
  state_data <- sensitivity[sensitivity$state_abbr == state, ]
  state_data$parameter <- factor(state_data$parameter, levels = parameter_order,
                                 labels = unname(parameter_labels))
  state_data$bound <- factor(state_data$bound, levels = c("lower", "upper"),
                             labels = c("Lower input bound", "Upper input bound"))
  state_data$tax_label <- factor(paste0("$", state_data$tax_increase_dollar, " tax increase"),
                                levels = c("$1 tax increase", "$2 tax increase"))
  state_data$index_label <- factor(scenario_labels[state_data$scenario],
                                   levels = c("Index = 1", "Index = 0"))
  # Use endpoints as a horizontal range and show the main estimate at zero.
  plot_keys <- c("state_abbr", "parameter", "tax_label", "index_label")
  lower <- aggregate(change_millions ~ state_abbr + parameter + tax_label + index_label,
    state_data[state_data$bound == "Lower input bound", ], min)
  upper <- aggregate(change_millions ~ state_abbr + parameter + tax_label + index_label,
    state_data[state_data$bound == "Upper input bound", ], max)
  bounds <- merge(lower, upper, by = plot_keys, suffixes = c("_lower", "_upper"))
  bounds$lower <- pmin(bounds$change_millions_lower, bounds$change_millions_upper)
  bounds$upper <- pmax(bounds$change_millions_lower, bounds$change_millions_upper)
  p <- ggplot2::ggplot(bounds, ggplot2::aes(y = parameter)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray55") +
    ggplot2::geom_segment(ggplot2::aes(x = lower, xend = upper, yend = parameter),
                          color = "#7899B5", linewidth = 1.2) +
    ggplot2::geom_point(ggplot2::aes(x = lower, color = "Lower input bound"), size = 3) +
    ggplot2::geom_point(ggplot2::aes(x = upper, color = "Upper input bound"), size = 3) +
    ggplot2::facet_grid(index_label ~ tax_label, scales = "free_x") +
    ggplot2::scale_color_manual(values = c("Lower input bound" = lower_color,
                                           "Upper input bound" = upper_color)) +
    ggplot2::labs(title = paste("One-way sensitivity:", state),
      x = "Change in five-year revenue gain versus main estimate (USD millions)",
      y = NULL, color = NULL) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(legend.position = "bottom", panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(), strip.text = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(size = 16, face = "bold"))
  ggplot2::ggsave(file.path(out_dir, paste0("sensitivity_", state, ".png")),
                  p, width = 12, height = 7, dpi = 300, bg = "white")
}

# --- Selected-state figure: three sensitivity conditions per state -----
comparison_states <- c("PA", "OK", "KY")
comparison_states <- comparison_states[comparison_states %in% states_to_run]
display_data <- sensitivity[sensitivity$state_abbr %in% comparison_states, ]
display_data$parameter[display_data$parameter %in% c("intensity_18_54", "intensity_55_plus")] <- "intensity"
range_keys <- c("state_abbr", "parameter", "scenario", "tax_increase_dollar")
lower <- aggregate(cbind(cumulative_gain, cumulative_gain_per_capita) ~
  state_abbr + parameter + scenario + tax_increase_dollar,
  display_data[display_data$bound == "lower", ], min)
upper <- aggregate(cbind(cumulative_gain, cumulative_gain_per_capita) ~
  state_abbr + parameter + scenario + tax_increase_dollar,
  display_data[display_data$bound == "upper", ], max)
ranges <- merge(lower, upper, by = range_keys, suffixes = c("_lower", "_upper"))
main_rows <- main[main$state_abbr %in% comparison_states, ]
main_rows <- merge(main_rows, data.frame(parameter = parameter_order), by = NULL)
ranges <- merge(ranges, main_rows,
  by = c("state_abbr", "parameter", "scenario", "tax_increase_dollar"),
  suffixes = c("", "_point"))
ranges$cumulative_gain_low <- pmin(ranges$cumulative_gain_lower, ranges$cumulative_gain_upper)
ranges$cumulative_gain_high <- pmax(ranges$cumulative_gain_lower, ranges$cumulative_gain_upper)
ranges$cumulative_gain_per_capita_low <- pmin(
  ranges$cumulative_gain_per_capita_lower, ranges$cumulative_gain_per_capita_upper)
ranges$cumulative_gain_per_capita_high <- pmax(
  ranges$cumulative_gain_per_capita_lower, ranges$cumulative_gain_per_capita_upper)
ranges$tax_scenario <- factor(paste0("$", ranges$tax_increase_dollar, " tax increase"),
  levels = c("$1 tax increase", "$2 tax increase"))
ranges$inflation_setting <- factor(ranges$scenario,
  levels = c("model_noinf", "model_inf"), labels = c("Index = 1", "Index = 0"))
ranges$state_abbr <- factor(ranges$state_abbr, levels = comparison_states)
ranges$parameter_label <- factor(
  unname(parameter_labels[as.character(ranges$parameter)]),
  levels = rev(unname(parameter_labels[parameter_order]))
)
ranges$parameter_y <- .25 + .75 * match(as.character(ranges$parameter_label),
                                       rev(unname(parameter_labels[parameter_order])))
ranges$plot_y <- ranges$parameter_y +
  ifelse(ranges$tax_scenario == "$1 tax increase", .12, -.12) +
  ifelse(ranges$inflation_setting == "Index = 1", .05, -.05)
state_bands <- data.frame(
  state_abbr = factor(comparison_states, levels = comparison_states),
  xmin = -Inf, xmax = Inf, ymin = .5, ymax = 3
)

make_panel <- function(measure, title, x_label, divisor, formatter, show_state = TRUE) {
  ggplot2::ggplot(ranges, ggplot2::aes(color = tax_scenario, shape = inflation_setting)) +
    ggplot2::geom_rect(
      data = state_bands, inherit.aes = FALSE,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      fill = "gray94", alpha = .35, color = NA
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = .data[[paste0(measure, "_low")]] / divisor,
        xmax = .data[[paste0(measure, "_high")]] / divisor,
        y = plot_y, group = interaction(tax_scenario, inflation_setting)),
      orientation = "y", width = .12, linewidth = .7
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = .data[[measure]] / divisor, y = plot_y,
        group = interaction(tax_scenario, inflation_setting)),
      size = 2.4
    ) +
    ggplot2::scale_color_manual(values = c("$1 tax increase" = "#0072B2",
      "$2 tax increase" = "#D55E00")) +
    ggplot2::scale_shape_manual(values = c("Index = 1" = 16, "Index = 0" = 17)) +
    ggplot2::scale_y_continuous(breaks = c(1, 1.75, 2.5),
      labels = rev(unname(parameter_labels[parameter_order])),
      limits = c(.5, 3), expand = c(0, 0)) +
    ggplot2::facet_grid(state_abbr ~ ., scales = "free_y", space = "free_y", switch = "y") +
    ggplot2::scale_x_continuous(labels = formatter, breaks = scales::breaks_pretty(n = 8)) +
    ggplot2::labs(title = title, x = x_label, y = NULL, color = "Tax scenario", shape = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "top", legend.box = "vertical",
      panel.grid.major.x = ggplot2::element_line(color = "gray80", linewidth = .4),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      strip.text.y.left = if (show_state) ggplot2::element_text(face = "bold", angle = 0) else ggplot2::element_blank(),
      strip.background.y = ggplot2::element_blank(),
      panel.spacing.y = grid::unit(.15, "lines"),
      plot.title = ggplot2::element_text(size = 15, face = "bold"))
}
absolute <- make_panel("cumulative_gain", "Absolute cumulative revenue gain",
  "Cumulative revenue gain, FY2028–FY2032", 1e6,
  function(x) paste0("$", format(x, big.mark = ",", trim = TRUE), "M"))
per_capita <- make_panel("cumulative_gain_per_capita", "Per-capita cumulative revenue gain",
  "Cumulative revenue gain per capita, FY2028–FY2032", 1,
  function(x) paste0("$", format(x, big.mark = ",", trim = TRUE)), show_state = FALSE)
combined <- gridExtra::arrangeGrob(absolute, per_capita, ncol = 2,
  top = grid::textGrob("Projected Cigarette Tax Revenue Gain by State: Three Elasticity Sensitivity Ranges",
    gp = grid::gpar(fontsize = 18, fontface = "bold")))
ggplot2::ggsave(file.path(out_dir, "selected_states_revenue_gain.png"), combined,
  width = 15, height = 10, dpi = 300, bg = "white")
message("Figures saved to: ", out_dir)

