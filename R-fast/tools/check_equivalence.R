# Local test, not needed to produce outputs. Function-level equivalence: runs the original model
# functions (R/02_model_functions.R at a git ref) and lib/tcp_fast.R on the same states and
# scenarios, and requires identical() results for every object they return, including the
# grid runner's tcp_tables() against the original generate_TCPoutput().
#
# usage: Rscript R-fast/tools/check_equivalence.R [--config=<config.yml>]
#          [--states=AK,CA] [--policy-years=2026,2040] [--ref=HEAD]
#   inputs.data_dir and inputs.prices come from the config (or --data-dir / --prices). --ref is the
#   git ref whose R/02_model_functions.R is the reference (default HEAD: this branch's original code).
tools_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
fast_dir <- dirname(tools_dir)
repo <- dirname(fast_dir)
source(file.path(fast_dir, "lib", "packages.R"))
use_packages(c("Rcpp", "usmap", "yaml", "dplyr", "readr"))
suppressMessages({ library(dplyr); library(readr) })
source(file.path(fast_dir, "lib", "config.R"))
settings <- read_settings(file.path(fast_dir, "config.yml"))
data_dir <- normalizePath(settings$get("inputs", "data_dir", type = "path", required = TRUE))
prices <- read.csv(settings$get("inputs", "prices", type = "path",
                                 default = file.path(repo, "data", "taxes", "cigarette_prices_by_state_2025.csv")),
                   stringsAsFactors = FALSE)
# Test-specific options: command line only, so the grid's states and policy years are not used.
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[1]) else default
}
states <- strsplit(opt("states", "AK,CA"), ",")[[1]]
policy_years <- as.integer(strsplit(opt("policy-years", "2026,2040"), ",")[[1]])
ref <- opt("ref", "HEAD")

orig_src <- system2("git", c("-C", shQuote(repo), "show", paste0(ref, ":R/02_model_functions.R")), stdout = TRUE)
drop <- grep("^packages <- c\\(|^\\s+\"ggpubr\"|^installed_packages|^if \\(any\\(installed_packages|install\\.packages\\(packages|^lapply\\(packages", orig_src)
orig <- new.env()
eval(parse(text = orig_src[-drop]), envir = orig)
fast <- new.env()
sys.source(file.path(fast_dir, "lib", "tcp_fast.R"), envir = fast)
has_kernel <- fast$load_kernel(file.path(fast_dir, "lib", "cohort_kernel.cpp"))
configs <- list(list(name = "R full", kernel = FALSE, full = TRUE),
                list(name = "R lean", kernel = FALSE, full = FALSE))
if (has_kernel) {
  configs <- c(configs, list(list(name = "kernel full", kernel = TRUE, full = TRUE),
                             list(name = "kernel lean", kernel = TRUE, full = FALSE)))
}

strip_output <- function(l) {
  for (k in c("male_prev_obj", "female_prev_obj", "male_base_prev_obj", "female_base_prev_obj")) l[[k]]$m_output <- NULL
  # the fast mortality objects also hold the age-group sums for the TCP tool tables
  for (k in c("male_mort_obj", "female_mort_obj", "male_base_mort_obj", "female_base_mort_obj")) {
    l[[k]]$m_SADgrp <- NULL; l[[k]]$m_YLLgrp <- NULL
  }
  l
}
check <- function(label, a, b) {
  ok <- identical(a, b)
  cat(sprintf("  %-36s %s\n", label, if (ok) "identical" else "DIFFERENT"))
  if (!ok) print(all.equal(a, b))
  ok
}

# deaths / lyg: the fast tables add an age column and give the ALL rows by age group (age at
# death) instead of one 0-99 total. Cohort rows must match the original exactly; the original's
# ALL total must equal 12-17 + 18-99 (ages 0-11 have no smoking-attributable deaths), to rounding.
check_mort <- function(label, a, b) {
  rownames(a) <- NULL
  vc <- setdiff(names(a), c("year", "cohort", "policy_year"))
  bc <- b[b$cohort != "ALL", setdiff(names(b), "age")]; rownames(bc) <- NULL
  ok1 <- check(paste(label, "(cohorts)"), a[a$cohort != "ALL", ], bc)
  ao <- a[a$cohort == "ALL", ]
  g <- function(age) b[b$cohort == "ALL" & b$age == age, ]
  s <- g("12-17"); s18 <- g("18-99")
  ok2 <- identical(ao$year, s$year) && identical(ao$year, s18$year)
  for (v in vc) ok2 <- ok2 && isTRUE(all.equal(ao[[v]], s[[v]] + s18[[v]], tolerance = 1e-10))
  cat(sprintf("  %-36s %s\n", paste(label, "(ALL = 12-17 + 18-99)"), if (ok2) "equal to 1e-10" else "DIFFERENT"))
  ok1 && ok2
}

prices$State <- toupper(trimws(prices$State))
all_ok <- TRUE
old_wd <- setwd(dirname(data_dir))
for (st in states) {
  fipscode <- fast$abbr_to_fips(st)
  initprice <- as.numeric(prices$default_init_price[prices$State == st][1])
  memo <- new.env()  # tcp_tables() state memo, reused across this state's scenarios as the grid does
  for (tax in c(0.5, 2)) {
    for (py in policy_years) {
      cat(sprintf("%s  base price %.2f  tax +%.2f  policy year %d\n", st, initprice, tax, py))
      te_o <- orig$tax_effectCalculation(initprice = initprice, tax = tax, policyYear = py)
      te_f <- fast$tax_effectCalculation(initprice = initprice, tax = tax, policyYear = py)
      all_ok <- check("tax_effectCalculation", te_o, te_f) && all_ok

      t0 <- Sys.time(); r_o <- orig$runstates(fipscode, te_o$m.initiation.effect, te_o$m.cessation.effect)
      t_o <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      g_o <- orig$generate_TCPoutput(r_o$l_prev_out, fipscode, py, policy_name = "taxes", write_files = FALSE,
                                     out_root = file.path(tempdir(), "tcp_tool"))
      times <- c(original = t_o)

      for (cfg in configs) {
        options(tcp_fast.kernel = cfg$kernel)
        fast$.cache$key <- NULL
        invisible(fast$get_state(fipscode, data_dir))
        t0 <- Sys.time()
        r_f <- fast$runstates(fipscode, te_f$m.initiation.effect, te_f$m.cessation.effect,
                              data_dir = data_dir, full = cfg$full)
        times[cfg$name] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        if (cfg$full) {
          all_ok <- check(paste(cfg$name, "l_prev_out"), strip_output(r_o$l_prev_out), strip_output(r_f$l_prev_out)) && all_ok
          all_ok <- check(paste(cfg$name, "df_CSprevs.by.state"), r_o$df_CSprevs.by.state, r_f$df_CSprevs.by.state) && all_ok
          all_ok <- check(paste(cfg$name, "df_mort.outputs"), r_o$df_mort.outputs, r_f$df_mort.outputs) && all_ok
        }
        g_f <- fast$generate_TCPoutput(r_f$l_prev_out, fipscode, py, policy_name = "taxes", write_files = FALSE)
        for (k in c("deaths", "lyg", "results")) {
          a <- g_o[[k]]; b <- g_f[[k]]
          rownames(a) <- rownames(b) <- NULL
          all_ok <- (if (k == "results") check(paste(cfg$name, "TCP", k), a, b)
                     else check_mort(paste(cfg$name, "TCP", k), a, b)) && all_ok
        }
        if (!cfg$full) {
          tt <- fast$tcp_tables(r_f$l_prev_out, py, memo)
          for (k in c("deaths", "lyg", "results")) {
            a <- g_o[[k]]; rownames(a) <- NULL
            b <- fast$tcp_table_df(tt[[k]])
            all_ok <- (if (k == "results") check(paste(cfg$name, "tcp_tables", k), a, b)
                       else check_mort(paste(cfg$name, "tcp_tables", k), a, b)) && all_ok
          }
        }
      }
      cat("  runstates time:", paste(sprintf("%s %.3fs", names(times), times), collapse = ", "), "\n")
    }
  }
}
setwd(old_wd)
cat(if (all_ok) "\nALL CHECKS IDENTICAL\n" else "\nSOME CHECKS DIFFER\n")
quit(status = if (all_ok) 0 else 1)
