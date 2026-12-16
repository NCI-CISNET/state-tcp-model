# Sensitivity analysis of five-year cumulative cigarette tax revenue.
# Use --plot-only to plot the saved Word table without rerunning the model.

source("02_code/tax-model/00_config.R", local = TRUE)
use_packages(c("flextable", "officer", "xml2", "ggplot2", "scales"))

output_dir <- file.path(data_output_dir, "uncertainty_analysis")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
policy_years <- policy_year_default:(policy_year_default + 4L)
analyses <- c("init", "cess", "intensity", "combined")
plot_only <- "--plot-only" %in% commandArgs(trailingOnly = TRUE)

if (!plot_only) {
  source("02_code/tax-model/05_projection_functions.R", local = TRUE)

  # Each row specifies the input endpoints for a sensitivity scenario.
  # Combined effects pair stronger or weaker behavioral responses across inputs.
  scenarios <- data.frame(
    analysis = c(rep("init", 2), rep("cess", 2), rep("intensity", 2), rep("combined", 2)),
    endpoint = rep(c("lower", "upper"), 4),
    initiation = c("ci_min", "ci_max", rep("estimate", 4), "ci_min", "ci_max"),
    cessation = c(rep("estimate", 2), "ci_min", "ci_max", rep("estimate", 2), "ci_max", "ci_min"),
    intensity = c(rep("estimate", 4), "ci_min", "ci_max", "ci_min", "ci_max"),
    stringsAsFactors = FALSE
  )

  # The indexed scenario follows the manuscript convention: the nominal
  # tax increase remains constant over time (model_noinf).
  cumulative_revenue <- function(state, fips, tax, scenario) {
    projection <- project_state(
      state, fips, tax,
      init_elasticities = init_elasticities[[scenario$initiation]],
      cess_elasticities = cess_elasticities[[scenario$cessation]],
      intensity_elasticities = intensity_elasticities[[scenario$intensity]],
      include_unindexed = FALSE
    )
    annual <- projection$annual_summary
    sum(annual$state_revenue_model_scaled[
      annual$scenario == "model_noinf" & annual$Calendar_Year %in% policy_years
    ])
  }

  # Calculate both endpoints for every state, tax increase, and analysis.
  results <- vector("list", nrow(states) * length(tax_increases) * nrow(scenarios))
  i <- 1L
  for (s in seq_len(nrow(states))) {
    for (tax in tax_increases) {
      for (j in seq_len(nrow(scenarios))) {
        scenario <- scenarios[j, , drop = FALSE]
        results[[i]] <- data.frame(
          state = states$state_abbr[s],
          tax_increase = tax,
          analysis = scenario$analysis,
          endpoint = scenario$endpoint,
          revenue = cumulative_revenue(states$state_abbr[s], states$state_fips[s], tax, scenario)
        )
        i <- i + 1L
      }
    }
  }
  results <- do.call(rbind, results)

  # Sort the two revenue endpoints numerically for each analysis.
  lower <- results[results$endpoint == "lower", c("state", "tax_increase", "analysis", "revenue")]
  upper <- results[results$endpoint == "upper", c("state", "tax_increase", "analysis", "revenue")]
  ranges <- merge(lower, upper, by = c("state", "tax_increase", "analysis"),
                  suffixes = c("_lower", "_upper"))
  ranges$minimum <- pmin(ranges$revenue_lower, ranges$revenue_upper)
  ranges$maximum <- pmax(ranges$revenue_lower, ranges$revenue_upper)
  ranges <- ranges[, c("state", "tax_increase", "analysis", "minimum", "maximum")]
  ranges <- ranges[order(ranges$state, ranges$tax_increase, ranges$analysis), ]

  # Format the publication table in millions of dollars.
  format_range <- function(state, tax, analysis) {
    row <- ranges[ranges$state == state & ranges$tax_increase == tax &
                    ranges$analysis == analysis, ]
    sprintf("$%s–$%s",
            formatC(row$minimum / 1e6, format = "f", digits = 1, big.mark = ","),
            formatC(row$maximum / 1e6, format = "f", digits = 1, big.mark = ","))
  }
  state_names <- sort(states$state_abbr)
  table <- data.frame(State = state_names, stringsAsFactors = FALSE)
  for (tax in tax_increases) {
    for (analysis in analyses) {
      table[[paste(tax, analysis, sep = "_")]] <- vapply(
        state_names, format_range, character(1), tax = tax, analysis = analysis
      )
    }
  }

  # Supplementary Word table with grouped tax headings.
  sensitivity_table <- flextable::flextable(table)
  sensitivity_table <- flextable::delete_part(sensitivity_table, part = "header")
  sensitivity_table <- flextable::add_header_row(
    sensitivity_table, values = c("State", "Init", "Cess", "Intensity", "Combined",
                                  "Init", "Cess", "Intensity", "Combined"),
    colwidths = rep(1L, ncol(table))
  )
  sensitivity_table <- flextable::add_header_row(
    sensitivity_table,
    values = c("", sprintf("$%g tax increase", tax_increases)),
    colwidths = c(1L, rep(length(analyses), length(tax_increases)))
  )
  sensitivity_table <- flextable::border_remove(sensitivity_table)
  rule <- officer::fp_border(color = "gray40", width = 0.7)
  sensitivity_table <- flextable::hline_top(sensitivity_table, border = rule, part = "header")
  sensitivity_table <- flextable::hline_bottom(sensitivity_table, border = rule, part = "header")
  sensitivity_table <- flextable::hline_bottom(sensitivity_table, border = rule, part = "body")
  sensitivity_table <- flextable::font(sensitivity_table, fontname = "Arial", part = "all")
  sensitivity_table <- flextable::fontsize(sensitivity_table, size = 9, part = "all")
  sensitivity_table <- flextable::bold(sensitivity_table, bold = TRUE, part = "header")
  sensitivity_table <- flextable::align(sensitivity_table, align = "center", part = "header")
  sensitivity_table <- flextable::align(sensitivity_table, align = "right", part = "body")
  sensitivity_table <- flextable::align(sensitivity_table, j = 1, align = "left", part = "body")
  sensitivity_table <- flextable::padding(sensitivity_table, padding = 3, part = "all")
  sensitivity_table <- flextable::width(sensitivity_table, j = 1, width = 0.65)
  sensitivity_table <- flextable::width(sensitivity_table, j = 2:ncol(table), width = 1.15)
  sensitivity_table <- flextable::set_table_properties(sensitivity_table, layout = "fixed")

  # Use landscape pages for the two tax groups.
  section <- officer::prop_section(
    page_size = officer::page_size(width = 11, height = 8.5, orient = "landscape"),
    page_margins = officer::page_mar(top = 0.5, bottom = 0.5, left = 0.5, right = 0.5)
  )
  document <- officer::read_docx()
  document <- officer::body_set_default_section(document, section)
  document <- flextable::body_add_flextable(document, sensitivity_table)
  print(document, target = file.path(output_dir, "supplemental_sensitivity_table.docx"))
} else {
  # Read the published Word table. Its values are rounded to $0.1 million.
  word_file <- file.path(output_dir, "supplemental_sensitivity_table.docx")
  doc <- xml2::read_xml(unz(word_file, "word/document.xml"))
  ns <- xml2::xml_ns(doc)
  rows <- xml2::xml_find_all(doc, ".//w:tbl[1]/w:tr", ns)
  cells <- lapply(rows, function(row) {
    columns <- xml2::xml_find_all(row, "./w:tc", ns)
    vapply(columns, function(cell)
      paste0(xml2::xml_text(xml2::xml_find_all(cell, ".//w:t", ns)), collapse = ""),
      character(1))
  })
  body <- Filter(function(x) length(x) == 9L && grepl("^[A-Z]{2}$", x[1]), cells)
  ranges <- do.call(rbind, lapply(body, function(row) {
    values <- gsub(",", "", row[-1], fixed = TRUE)
    endpoints <- lapply(values, function(x)
      as.numeric(regmatches(x, gregexpr("[0-9]+([.][0-9]+)?", x))[[1]]) * 1e6)
    data.frame(state = row[1], tax_increase = rep(tax_increases, each = length(analyses)),
               analysis = rep(analyses, times = length(tax_increases)),
               minimum = vapply(endpoints, min, numeric(1)),
               maximum = vapply(endpoints, max, numeric(1)))
  }))
  state_names <- sort(unique(ranges$state))
}

# The main projection supplies the unrounded reference revenue.
main <- readRDS(file.path(model_output_dir, "all_projection.rds"))$annual_summary
main <- main[main$scenario == "model_noinf" & main$Calendar_Year %in% policy_years, ]
reference <- aggregate(state_revenue_model_scaled ~ state_abbr + tax_increase_dollar,
                       data = main, FUN = sum)
names(reference) <- c("state", "tax_increase", "main_revenue")
plot_data <- merge(ranges, reference, by = c("state", "tax_increase"))
plot_data$lower_change <- plot_data$minimum / plot_data$main_revenue - 1
plot_data$upper_change <- plot_data$maximum / plot_data$main_revenue - 1
plot_data$tax_label <- sprintf("$%g tax increase", plot_data$tax_increase)
plot_data$analysis <- factor(plot_data$analysis, levels = analyses)
offset <- c(init = 0.27, cess = 0.09, intensity = -0.09, combined = -0.27)
x_limits <- range(c(0, plot_data$lower_change, plot_data$upper_change), finite = TRUE)

write_sensitivity_plot <- function(path, states_per_page = 17L) {
  grDevices::pdf(path, width = 12, height = 9.5, onefile = TRUE)
  on.exit(grDevices::dev.off())
  pages <- split(state_names, ceiling(seq_along(state_names) / states_per_page))
  for (page_states in pages) {
    d <- plot_data[plot_data$state %in% page_states, ]
    d$y <- match(d$state, rev(page_states)) + offset[as.character(d$analysis)]
    points <- unique(d[, c("state", "tax_label")])
    points$y <- match(points$state, rev(page_states))
    p <- ggplot2::ggplot(d) +
      ggplot2::geom_vline(xintercept = 0, color = "gray55", linetype = "dashed") +
      ggplot2::geom_segment(ggplot2::aes(x = lower_change, xend = upper_change,
        y = y, yend = y, color = analysis), linewidth = 1) +
      ggplot2::geom_point(data = points, ggplot2::aes(x = 0, y = y), size = 1.8) +
      ggplot2::facet_wrap(~ tax_label, nrow = 1) +
      ggplot2::scale_y_continuous(breaks = seq_along(page_states), labels = rev(page_states)) +
      ggplot2::scale_x_continuous(labels = scales::label_percent()) +
      ggplot2::scale_color_manual(
        values = c(init = "#0072B2", cess = "#D55E00", intensity = "#009E73", combined = "#666666"),
        labels = c("Initiation", "Cessation", "Intensity", "Combined")) +
      ggplot2::coord_cartesian(xlim = x_limits) +
      ggplot2::labs(x = "Change in five-year cumulative revenue vs. main estimate, with indexing for inflation",
                    y = NULL, color = NULL) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank(),
                     panel.grid.major.y = ggplot2::element_blank(),
                     strip.text = ggplot2::element_text(face = "bold"))
    print(p)
  }
}
write_sensitivity_plot(file.path(output_dir, "supplemental_sensitivity_plot.pdf"))
