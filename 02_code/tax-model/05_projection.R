# Project state revenue and health outcomes under future tax increases.

source("/Users/wangmengyao/Desktop/Github/tax-modeling/02_code/tax-model/05_projection_core.R", local = TRUE)

projection_output_path <- file.path(model_output_dir, "all_projection.rds")

# --- Projection simulations --------------------------------------------

annual_list <- list()
mort_list <- list()
annual_idx <- 1L
mort_idx <- 1L

for (i in seq_len(nrow(states))) {
  state <- states$state_abbr[i]
  fips <- states$state_fips[i]
  
  for (j in seq_along(tax_increases)) {
    tax <- tax_increases[j]
    result <- project_state(state, fips, tax,
                             init_elasticities = init_elasticities$estimate,
                             cess_elasticities = cess_elasticities$estimate,
                             intensity_elasticities = intensity_elasticities$estimate)
    
    annual <- result$annual_summary
    annual$state_fips <- fips
    annual$state_abbr <- state
    
    mort <- result$mort_summary
    mort$state_fips <- fips
    mort$state_abbr <- state
    mort$policy_year <- policy_year_default
    mort$tax_increase_dollar <- tax
    
    if (j == 1L) {
      baseline_annual <- annual[annual$scenario == "baseline", , drop = FALSE]
      baseline_mort <- mort[mort$scenario == "baseline", , drop = FALSE]
      baseline_annual$tax_increase_dollar <- baseline_mort$tax_increase_dollar <- 0
      
      annual_list[[annual_idx]] <- baseline_annual
      mort_list[[mort_idx]] <- baseline_mort
      annual_idx <- annual_idx + 1L
      mort_idx <- mort_idx + 1L
    }
    
    annual_list[[annual_idx]] <- annual[annual$scenario != "baseline", , drop = FALSE]
    mort_list[[mort_idx]] <- mort[mort$scenario != "baseline", , drop = FALSE]
    annual_idx <- annual_idx + 1L
    mort_idx <- mort_idx + 1L
  }
}

all_projection <- list(
  metadata = list(
    policy_year = policy_year_default,
    tax_increases = tax_increases,
    init_elasticities = init_elasticities$estimate,
    cess_elasticities = cess_elasticities$estimate,
    intensity_elasticities = intensity_elasticities$estimate,
    inflation_adjustment_rate = inflation_adjustment_rate,
    policy_baseline_price_year = price_year,
    policy_baseline_tax_year = price_year,
    observed_price_tax_years = year_min:price_year,
    cpd_model_years = year_min:year_max,
    scaling_reference_year = scaling_year,
    cpd_path = normalizePath(cpd_file, winslash = "/", mustWork = TRUE),
    price_tax_path = normalizePath(price_file, winslash = "/", mustWork = TRUE),
    baseline_revenue_path = normalizePath(file.path(model_output_dir, "baseline_revenue.rds"),
                                          winslash = "/", mustWork = TRUE),
    population_path = normalizePath(population_path, winslash = "/", mustWork = TRUE),
    target_state_fips = states$state_fips,
    projection_years = year_min:year_max,
    generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  ),
  annual_summary = do.call(rbind, annual_list),
  mort_summary = do.call(rbind, mort_list)
)

saveRDS(all_projection, projection_output_path, compress = "xz")
message("Projection simulations saved to: ", projection_output_path)
