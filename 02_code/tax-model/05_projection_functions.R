# Project state revenue and health outcomes under future tax increases.

source("02_code/tax-model/00_config.R", local = TRUE)
source(file.path(repo_root, "02_code", "tax-model", "02_model_functions.R"), local = TRUE)

use_packages(c("openxlsx", "data.table"))

price_file <- file.path(input_root, "data_for_tcp_revenue.csv")
cpd_file <- file.path(input_root, "SHG_08252026.csv")
population_path <- file.path(intermediate_dir, "population.xlsx")

# --- Inputs -------------------------------------------------------------

price_raw <- utils::read.csv(price_file, stringsAsFactors = FALSE)
price_df <- data.frame(
  state_abbr = toupper(trimws(price_raw$state)),
  Calendar_Year = as.integer(price_raw$year),
  state_tax_rate_cent = as.numeric(price_raw$state_tax_rate_cent),
  state_price_per_pack_wt_cent = as.numeric(price_raw$state_price_per_pack_wt_cent),
  stringsAsFactors = FALSE
)

base_rev <- readRDS(file.path(model_output_dir, "baseline_revenue.rds"))
base_rev$state_abbr <- toupper(trimws(base_rev$state_abbr))
scales <- unique(base_rev[, c("state_abbr", "Calendar_Year", "scale_factor")])

pop_updates <- openxlsx::read.xlsx(population_path)
pop_updates$state_fips <- sprintf("%02d", as.integer(pop_updates$state_fips))
pop_updates$AGE <- as.integer(pop_updates$AGE)
pop_updates$Calendar_Year <- as.integer(pop_updates$Calendar_Year)
pop_updates$population_update <- as.numeric(pop_updates$population)
pop_updates <- pop_updates[
  pop_updates$Calendar_Year >= year_min &
    pop_updates$Calendar_Year <= year_max, ,
  drop = FALSE
]

states <- state_lookup[, c("state_abbr", "state_fips")]

# Use each year's SHG baseline CPD, including the future model trajectory.
cpd_df <- cpd_long_df(
  data.table::fread(cpd_file,
                    select = c("st_fips", "coh", "age", "per", "sex", paste0("p_v1_cpd", 1:6)),
                    data.table = FALSE),
  states, year_min, year_max
)
cpd_df <- cpd_df[!is.na(cpd_df$state_abbr), , drop = FALSE]
cpd_df$avg_cpd <- as.numeric(as.matrix(cpd_df[, paste0("CAT", 1:6)]) %*% cpd_category_values)
cpd_df$avg_cpd[is.na(cpd_df$avg_cpd) & cpd_df$AGE < 8L] <- 0
cpd_df <- cpd_df[, c("state_abbr", "sex", "AGE", "Calendar_Year", "avg_cpd")]
if (anyDuplicated(cpd_df[c("state_abbr", "sex", "AGE", "Calendar_Year")]) ||
    nrow(cpd_df) != nrow(states) * 200L * length(year_min:year_max) ||
    any(!is.finite(cpd_df$avg_cpd) | cpd_df$avg_cpd < 0))
  stop("Missing, duplicated, or invalid annual age-sex CPD inputs.")

# --- Projection helpers ------------------------------------------------

# Replace model population with projection population.
update_pop <- function(prev_df, pop_updates) {
  keys <- c("state_fips", "sex", "AGE", "Calendar_Year")
  prev_df <- merge(
    prev_df, pop_updates[, c(keys, "population_update")],
    by = keys, all.x = TRUE, sort = FALSE
  )
  
  prev_df$population <- prev_df$population_update
  prev_df$smokers <- prev_df$prevalence * prev_df$population
  prev_df$population_update <- NULL
  prev_df
}

# Calculate annual revenue for one projection scenario.
proj_summary <- function(prev_df, rev_input, scenario, tax, inflation, intensity_elasticities) {
  keys <- c("sex", "AGE", "Calendar_Year")
  df <- merge(prev_df[, c(keys, "population", "smokers")], rev_input,
              by = keys, all.x = TRUE, sort = FALSE)
  
  post <- df$Calendar_Year >= policy_year_default
  tax_effect <- tax * (scenario != "baseline")
  inflation_factor <- if (inflation)
    inflation_adjustment_rate^(df$Calendar_Year[post] - policy_year_default) else 1
  
  df$tax_increase_dollar_effective <- 0
  df$tax_increase_dollar_effective[post] <- tax_effect * inflation_factor
  df$state_tax_rate_dollar_proj <- df$baseline_tax_rate_dollar + df$tax_increase_dollar_effective
  df$policy_price <- df$base_price + df$tax_increase_dollar_effective
  
  midpoint_price <- (df$base_price + df$policy_price) / 2
  price_change <- df$tax_increase_dollar_effective / midpoint_price
  cpd_pct_change <- intensity_elasticities[df$AGE + 1L] * price_change
  df$avg_cpd_proj <- df$avg_cpd * (2 + cpd_pct_change) / (2 - cpd_pct_change)
  
  revenue <- revenue_calc(df$smokers, df$avg_cpd_proj, df$state_tax_rate_dollar_proj)
  df$cigarette_packs_smoked_total <- revenue$total_packs
  df$state_revenue_model <- revenue$revenue
  
  annual <- aggregate(
    cbind(population, smokers, cigarette_packs_smoked_total, state_revenue_model) ~ Calendar_Year,
    data = df, FUN = function(x) sum(x, na.rm = TRUE)
  )
  
  annual_policy <- unique(df[, c(
    "Calendar_Year", "state_tax_rate_dollar_proj", "base_price", "policy_price",
    "tax_increase_dollar_effective", "latest_scaling_factor"
  )])
  annual <- merge(annual, annual_policy, by = "Calendar_Year", sort = TRUE)
  
  annual$scenario <- scenario
  annual$policy_year <- policy_year_default
  annual$tax_increase_dollar <- tax
  annual$prevalence_all_ages <- annual$smokers / annual$population
  annual$state_revenue_model_scaled <- annual$state_revenue_model * annual$latest_scaling_factor
  
  annual[, c(
    "scenario", "Calendar_Year", "policy_year", "tax_increase_dollar",
    "population", "smokers", "prevalence_all_ages", "cigarette_packs_smoked_total",
    "state_tax_rate_dollar_proj", "base_price", "policy_price",
    "tax_increase_dollar_effective", "state_revenue_model",
    "latest_scaling_factor", "state_revenue_model_scaled"
  )]
}

# Format annual mortality outcomes for one scenario.
mort_summary <- function(mort_df, scenario_name) {
  out <- mort_df[
    mort_df$gender == "Both" & mort_df$year >= year_min & mort_df$year <= year_max,
    c("year", "LYG", "LYGcum", "SADsAverted", "SADsAvertedcum"),
    drop = FALSE
  ]

  names(out)[names(out) == "year"] <- "Calendar_Year"
  out$scenario <- scenario_name

  out[, c("scenario", "Calendar_Year", "LYG", "LYGcum", "SADsAverted", "SADsAvertedcum")]
}

# Run all projection scenarios for one state and tax increase.
project_state <- function(state_abbr, state_fips, tax,
                          init_elasticities, cess_elasticities, intensity_elasticities,
                          include_unindexed = TRUE) {
  init_price <- price_df$state_price_per_pack_wt_cent[
    price_df$state_abbr == state_abbr & price_df$Calendar_Year == price_year][1] / 100
  
  state_cpd <- cpd_df[cpd_df$state_abbr == state_abbr, , drop = FALSE]
  state_price_tax <- price_df[
    price_df$state_abbr == state_abbr &
      price_df$Calendar_Year >= year_min & price_df$Calendar_Year <= price_year, , drop = FALSE]
  
  state_scales <- scales[scales$state_abbr == state_abbr, , drop = FALSE]
  
  message(sprintf("Running projection for %s (%s): +$%.2f in %d through %d",
                  state_abbr, state_fips, tax, policy_year_default, year_max))
  
  noinf_effects <- tax_effectCalculation(
    init_price, tax, startbc, endyear, policy_year_default,
    init_elasticities = init_elasticities, cess_elasticities = cess_elasticities,
    cesdecay = cessation_effect_decay, apply_inflation_adjustment = FALSE,
    inflation_adjustment_rate = inflation_adjustment_rate
  )
  inf_effects <- tax_effectCalculation(
    init_price, tax, startbc, endyear, policy_year_default,
    init_elasticities = init_elasticities, cess_elasticities = cess_elasticities,
    cesdecay = cessation_effect_decay, apply_inflation_adjustment = TRUE,
    inflation_adjustment_rate = inflation_adjustment_rate
  )
  
  models <- list(model_noinf = runstates(
    state_fips, noinf_effects$m.initiation.effect, noinf_effects$m.cessation.effect))
  if (include_unindexed) models$model_inf <- runstates(
    state_fips, inf_effects$m.initiation.effect, inf_effects$m.cessation.effect)
  
  # Extract the no-policy baseline embedded in the index = 1 simulation.
  baseline_prev <- list(
    m_M_smokers = models$model_noinf$l_prev_out$male_base_prev_obj$m_smokersAP,
    m_F_smokers = models$model_noinf$l_prev_out$female_base_prev_obj$m_smokersAP,
    m_M_popAP = models$model_noinf$l_prev_out$male_base_prev_obj$m_popAP,
    m_F_popAP = models$model_noinf$l_prev_out$female_base_prev_obj$m_popAP
  )
  
  prev <- list(
    baseline = prevalence_long_df(baseline_prev, "baseline", state_fips, state_abbr,
                                  policy_year_default, tax, year_min, year_max),
    model_noinf = prevalence_long_df(models$model_noinf$l_prev_out, "model_noinf", state_fips, state_abbr,
                                     policy_year_default, tax, year_min, year_max)
  )
  if (include_unindexed) prev$model_inf <- prevalence_long_df(
    models$model_inf$l_prev_out, "model_inf", state_fips, state_abbr,
    policy_year_default, tax, year_min, year_max)
  
  state_pop <- pop_updates[pop_updates$state_fips == state_fips, ]
  prev <- lapply(prev, update_pop, pop_updates = state_pop)
  
  # Prepare revenue inputs shared across scenarios.
  keys <- c("sex", "AGE", "Calendar_Year")
  rev_input <- merge(
    unique(prev$baseline[, keys]),
    state_cpd[, c(keys, "avg_cpd")],
    by = keys, all.x = TRUE, sort = FALSE
  )
  
  if (any(!is.finite(rev_input$avg_cpd))) stop("Missing annual CPD inputs for ", state_abbr)
  
  price_match <- match(rev_input$Calendar_Year, state_price_tax$Calendar_Year)
  rev_input$base_price <- state_price_tax$state_price_per_pack_wt_cent[price_match] / 100
  rev_input$base_price[is.na(rev_input$base_price)] <- init_price
  
  rev_input$baseline_tax_rate_dollar <- state_price_tax$state_tax_rate_cent[price_match] / 100
  reference_tax <- state_price_tax$state_tax_rate_cent[state_price_tax$Calendar_Year == price_year][1] / 100
  rev_input$baseline_tax_rate_dollar[is.na(rev_input$baseline_tax_rate_dollar)] <- reference_tax
  # Use each year's factor for FY2010-FY2025; hold FY2025 fixed from FY2026 onward.
  scale_match <- match(pmin(rev_input$Calendar_Year, scaling_year), state_scales$Calendar_Year)
  rev_input$latest_scaling_factor <- state_scales$scale_factor[scale_match]
  if (any(!is.finite(rev_input$latest_scaling_factor) | rev_input$latest_scaling_factor <= 0))
    stop("Missing or invalid annual scaling factors for ", state_abbr)
  
  annual_summary <- do.call(rbind, lapply(names(prev), function(scenario)
    proj_summary(prev[[scenario]], rev_input, scenario, tax,
                 inflation = scenario == "model_inf", intensity_elasticities = intensity_elasticities)))
  
  baseline_mort <- mort_summary(models$model_noinf$df_mort.outputs, "baseline")
  baseline_mort[c("LYG", "LYGcum", "SADsAverted", "SADsAvertedcum")] <- 0
  
  mortality <- rbind(baseline_mort, mort_summary(models$model_noinf$df_mort.outputs, "model_noinf"))
  if (include_unindexed) mortality <- rbind(
    mortality, mort_summary(models$model_inf$df_mort.outputs, "model_inf"))
  
  list(annual_summary = annual_summary, mort_summary = mortality)
}
