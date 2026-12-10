# TCP tool files for the cigarette-tax scenario grid, for every state and the US, computed in
# parallel with the fast model in lib/tcp_fast.R. See README.md for what is computed and how it
# differs from the original R/ pipeline.
#
# The grid is every price-per-pack target (grid.ppp_targets) crossed with every added tax
# (grid.added_taxes), for each policy year (grid.policy_years). A scenario's effect depends only on
# its total tax increase, max(0, target - state price) + added tax, so tags with the same total
# give identical outputs: only one representative per total is run, and jobs.csv records which
# file tags each representative covers. Tags that share a representative link to one file rather
# than holding copies: link = symlink (the default) makes relative symlinks, the cheapest on APFS;
# hard makes hard links; off writes copies. aws s3 cp/sync follows symlinks, so a bucket gets
# real files either way.
#
# grid.final_dir: the TCP tool files that processing.ipynb and update_us_results.py produced from
#   the original per-scenario outputs: <ST>/<policy year>/{deaths,lyg,results}/<type>_<ppp>_t<tax>.csv
#   for every tag, with *_diff columns in results and values at 6 significant digits; and the same
#   for US: deaths and lyg summed over the states run, and (with inputs.population_csv) results
#   weighted by the standardized model population. The US files are built from what the workers
#   return, without reading any files back. Values are the model's exact doubles; the notebook's
#   were read back from CSV by pandas, which left rounding noise in a few near-zero US sums (on the
#   2025 inputs, 7 of 98,280 files have one cell that is ~1e-29 there and exactly 0 here).
# grid.raw_dir: one CSV per (state, representative scenario, output type) with all policy years
#   stacked, as the original per-scenario runs wrote them: <ST>_{deaths,lyg,results}_<ppp>_t<tax>.csv
# grid.coef_dir: the same results packed for the TCP tool (lib/coefficients.R): one file per policy
#   year holding every state and tag, and one with the baselines and US population weights, which
#   the TCP tool decodes in the browser (building the US from the states). Set it instead of, or as
#   well as, grid.final_dir; without final_dir no per-tag CSVs are written.
# grid.coef_target: compact (default, pack_compact_opts(), ~3.3 MB: with grid.coef_fix (default)
#   every number the website shows has the CSVs' text, as tcp-tool's check-packed-display.mjs
#   checks; without, 4 significant figures and within one displayed digit) or display
#   (pack_display_compact_opts(), ~2.2 MB, ~2.5 s slower: every value the website shows within one
#   displayed digit and every chart line within 0.25% of its height, as its check-packed-display.mjs
#   checks).
# grid.interp (default on) and grid.interp_levels (3 for display, 6 for compact with fixes, else 4):
#   with only coef_dir set, the model runs at that many taxes per state (153, 306 or 204 runs
#   instead of 843; the no-tax tables are the baseline columns of any run) and every scenario is
#   interpolated from them as a polynomial in the price change (interpolate_chunk()); every value
#   is within 0.026% (3), 0.0006% (4) or 2e-7% (6) of the model's
#   (experiments/interp_lab.R checks this, e.g. after changing the model or its inputs). The
#   per-tag and raw CSVs always come from exact runs.
#
# Scenario cache (grid.cache, default off; final files only): each representative's results are
# saved under a key made from everything they depend on: the state's model inputs (md5), the
# initial price and total tax, the policy years, the model code (lib/tcp_fast.R, model_inputs.R,
# us_results.R, cohort_kernel.cpp and compute_scenario() below) and the population file. A later
# run with the same key reuses the saved results instead of running the model; any change to those
# gives a new key, so the scenario is recomputed. It only helps when rerunning with the same inputs
# and model code (e.g. after changing the output or packing code), and saves ~5 s of ~14 s; it
# takes ~0.5 GB. Cache files live in tools::R_user_dir("tcp_fast", "cache")/scenarios/<code hash>;
# entries from other versions of the model code are removed when the cache is used.
#
# usage: Rscript R-fast/run_tax_grid.R [--config=<config.yml>] [--<setting>=<value> ...]
#   Settings come from R-fast/config.yml (see config.example.yml); a flag overrides one, e.g.
#   --states=AK,CA --final-dir=/tmp/out --cache=off (an empty value, --final-dir=, unsets one).
#   Settings: model-inputs, prices, population-csv, final-dir, raw-dir, coef-dir, states, policy-years,
#   ppp-targets, added-taxes, workers, chunk-size, kernel, link, cache, interp, interp-levels,
#   coef-hit-rate, coef-max-rel, coef-max-year.
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
# The workers make many short-lived vectors, and with R's small default vector heap they collect
# garbage very often. R reads the starting heap size (R_VSIZE) only at startup, so the script
# restarts itself once with a larger one: ~0.5 s faster for the full grid. Set R_VSIZE to choose
# another size. Only when run directly (sys.nframe() == 0): scripts that evaluate this file's
# set-up (experiments/interp_lab.R) keep running in their own process.
if (!nzchar(Sys.getenv("R_VSIZE")) && sys.nframe() == 0L) {
  Sys.setenv(R_VSIZE = "1G")
  quit(save = "no", status = system2(file.path(R.home("bin"), "Rscript"), shQuote(c(script, commandArgs(TRUE)))))
}
fast_dir <- dirname(script)
source(file.path(fast_dir, "lib", "packages.R"))
use_packages(c("Rcpp", "readr", "vroom", "usmap", "yaml", "jsonlite", "matrixStats"))
suppressMessages(library(parallel))  # readr is loaded only when CSVs are written (readr::)
source_compiled(file.path(fast_dir, "lib", "config.R"))
source_compiled(file.path(fast_dir, "lib", "tcp_fast.R"))
source_compiled(file.path(fast_dir, "lib", "model_inputs.R"))
source_compiled(file.path(fast_dir, "lib", "us_results.R"))
source_compiled(file.path(fast_dir, "lib", "coefficients.R"))

settings <- read_settings(file.path(fast_dir, "config.yml"))
repo <- dirname(fast_dir)
# The packed model inputs in this repo, or a folder holding state_inputs/ with the .RData files.
model_inputs <- normalizePath(settings$get("inputs", "model_inputs", type = "path",
                                           default = file.path(repo, "data", "model_inputs", "state_inputs.rds")), mustWork = TRUE)
# Decoded once here (shared streams) so the forked workers share it.
if (!dir.exists(model_inputs)) invisible(load_model_inputs(model_inputs))
prices_csv <- settings$get("inputs", "prices", type = "path",
                           default = file.path(repo, "data", "taxes", "cigarette_prices_by_state_2025.csv"))
population_csv <- settings$get("inputs", "population_csv", type = "path")
raw_dir <- settings$get("grid", "raw_dir", type = "path")
final_dir <- settings$get("grid", "final_dir", type = "path")
coef_dir <- settings$get("grid", "coef_dir", type = "path")
if (is.null(raw_dir) && is.null(final_dir) && is.null(coef_dir)) {
  stop("Set grid.final_dir, grid.coef_dir and/or grid.raw_dir (or --final-dir / --coef-dir / --raw-dir)")
}
# The TCP tool tables are needed for the per-tag CSVs and for the coefficients.
need_final <- !is.null(final_dir) || !is.null(coef_dir)
# Packing target: "display" (what the website shows: every displayed digit and chart line, see
# pack_display_compact_opts()) or "compact" (4 significant figures of the CSVs' values).
coef_target <- settings$get("grid", "coef_target", default = "compact")
base_opts <- switch(coef_target, display = pack_display_compact_opts(), compact = pack_compact_opts(),
                    stop("coef_target must be display or compact"))
coef_opts <- modifyList(base_opts, list(
  rel_tol = settings$get("grid", "coef_rel_tol", type = "nums", default = base_opts$rel_tol),
  hit_rate = settings$get("grid", "coef_hit_rate", type = "nums", default = base_opts$hit_rate),
  max_rel = settings$get("grid", "coef_max_rel", type = "nums", default = base_opts$max_rel),
  max_year = settings$get("grid", "coef_max_year", type = "int", default = base_opts$max_year)))
policy_years <- settings$get("grid", "policy_years", type = "ints", default = c(2026:2030, 2035, 2040))
ppp_targets <- settings$get("grid", "ppp_targets", type = "nums", default = seq(8, 15, by = 0.5))
added_taxes <- settings$get("grid", "added_taxes", type = "nums", default = c(0, 1, 1.5, 2, 2.5, 3))
states_opt <- settings$get("grid", "states", type = "chrs", default = "all")
# Throughput on a 6 performance + 6 efficiency core M3 Pro peaks at about 8 workers; more adds
# memory contention without adding speed.
# Default: all cores but two, leaving the machine usable (10 on a 12-core M3 Pro: the full grid in
# ~3.9 s; 12 saves only ~0.1 s more).
workers <- settings$get("grid", "workers", type = "int", default = max(1L, detectCores() - 2L, na.rm = TRUE))
coef_opts$workers <- workers
chunk_size <- settings$get("grid", "chunk_size", type = "int", default = 0L)
link_mode <- settings$get("grid", "link", default = "symlink")
if (link_mode == "on") link_mode <- "hard"  # the old --link=on
if (!link_mode %in% c("symlink", "hard", "off")) stop("link must be symlink, hard or off")
# Raw mode always computes: the raw files are the reference the final files are checked against.
use_cache <- settings$get("grid", "cache", type = "bool", default = FALSE) && is.null(raw_dir) && need_final
# Packed-only runs (no per-tag or raw CSVs) run the model at no tax and interp_levels taxes per
# state and fill in the grid from them (interpolate_chunk()); the CSVs always come from exact runs.
# 3 levels keep every value within 0.026% of the model's (well inside the display target), 4 within
# 0.0006% (the compact target's 4 significant figures).
# Display fixes (compact only): every number the website shows has the CSVs' text; see pack_fix_area().
coef_fix <- settings$get("grid", "coef_fix", type = "bool", default = coef_target == "compact")
if (coef_fix && coef_target != "compact") stop("grid.coef_fix needs coef_target: compact")
# 6 levels with fixes: interpolation then changes no displayed digit (4: 222 of 60 million).
interp_levels <- settings$get("grid", "interp_levels", type = "int",
                              default = if (coef_target == "display") 3L else if (coef_fix) 6L else 4L)
use_interp <- settings$get("grid", "interp", type = "bool", default = TRUE) && interp_levels > 0 &&
  is.null(raw_dir) && is.null(final_dir)
if (use_interp) use_cache <- FALSE
# grid.coef_basis: "fit" fits each state's packed data over all its scenarios; "nodes" (compact
# target only) fits it over the interpolation runs alone and maps the basis onto the scenarios
# through the interpolation weights (same file format; see pack_state_tables()).
coef_basis <- settings$get("grid", "coef_basis", default = "nodes")
if (coef_basis == "nodes" && !(use_interp && coef_target == "compact")) coef_basis <- "fit"
if (settings$get("grid", "kernel", type = "bool", default = TRUE)) load_kernel(file.path(fast_dir, "lib", "cohort_kernel.cpp"))
pack_load_kernel(file.path(fast_dir, "lib", "pack_kernel.cpp"))
value_cols <- list(deaths = c("deaths_avoided_males", "deaths_avoided_females"),
                   lyg = c("cLYG_males", "cLYG_females"),
                   results = c("males_baseline", "females_baseline", "males_policy", "females_policy",
                               "both_baseline", "both_policy"))

prices <- read.csv(prices_csv, stringsAsFactors = FALSE)
prices$State <- toupper(trimws(prices$State))
states <- sort(if (identical(states_opt, "all")) prices$State[prices$State %in% statepop$abbr] else toupper(states_opt),
               method = "radix")

build_jobs <- function(st) {
  initprice <- as.numeric(prices$default_init_price[prices$State == st][1])
  jobs <- list()
  for (tax in added_taxes) {
    for (ppp in ppp_targets) {
      key <- sprintf("%.4f", max(0, ppp - initprice) + tax)
      tag <- sprintf("%0.2f_t%0.2f", ppp, tax)
      if (is.null(jobs[[key]])) jobs[[key]] <- list(state = st, initprice = initprice, ppp = ppp, tax = tax, tags = tag)
      else jobs[[key]]$tags <- c(jobs[[key]]$tags, tag)
    }
  }
  unname(jobs)
}
jobs <- unlist(lapply(states, build_jobs), recursive = FALSE)
rep_tag <- function(job) sprintf("%0.2f_t%0.2f", job$ppp, job$tax)

jobs_df <- data.frame(state = sapply(jobs, `[[`, "state"), ppp = sapply(jobs, `[[`, "ppp"),
                      tax = sapply(jobs, `[[`, "tax"), tags = sapply(jobs, function(j) paste(j$tags, collapse = ";")))
for (d in c(raw_dir, final_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  write.csv(jobs_df, file.path(d, "jobs.csv"), row.names = FALSE)
}
if (!is.null(final_dir)) {
  for (st in c(states, "US")) for (py in policy_years) for (k in names(value_cols)) {
    dir.create(file.path(final_dir, st, py, k), recursive = TRUE, showWarnings = FALSE)
  }
}

# Hash of a string (written to a file, then md5), and of a set of files.
text_hash <- function(s) {
  f <- tempfile()
  on.exit(unlink(f))
  writeLines(s, f)
  unname(tools::md5sum(f))
}

# Scenario cache keys: everything a representative's results depend on. The model code's hash is
# completed (with compute_scenario()) and the cache folder set once that function is defined.
cache_root <- file.path(tools::R_user_dir("tcp_fast", "cache"), "scenarios")
cache_dir <- code_hash <- pop_hash <- state_hash <- NULL
if (use_cache) {
  code_files <- file.path(fast_dir, "lib", c("tcp_fast.R", "model_inputs.R", "us_results.R", "cohort_kernel.cpp"))
  code_hash <- unname(tools::md5sum(code_files))
  pop_hash <- if (is.null(population_csv)) "none" else text_hash(unname(tools::md5sum(population_csv)))
  t0 <- Sys.time()
  state_hash <- setNames(unlist(mclapply(states, function(st) {
    text_hash(state_inputs_hash(model_inputs, abbr_to_fips(st)))
  }, mc.cores = workers)), states)
  message(sprintf("input hashes: %.1fs", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
scenario_key <- function(job) {
  total_tax <- max(0, job$ppp - job$initprice) + job$tax
  text_hash(paste(job$state, state_hash[[job$state]], sprintf("%.10f", job$initprice), sprintf("%.10f", total_tax),
                  paste(policy_years, collapse = ","), pop_hash, sep = "|"))
}

# Loaded before the workers fork so they share it.
us_pop <- NULL
if (need_final && !is.null(population_csv)) {
  t0 <- Sys.time()
  us_pop <- load_us_population(population_csv)
  message(sprintf("population weights: %.1fs", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

# Tables are list(labels = <data frame of the non-value columns, including policy_year>,
# values = <matrix of the value columns>), stacked over policy years (see tcp_tables()).

fmt6 <- function(x) {
  s <- sprintf("%.6g", x)
  s[is.na(x)] <- ""
  s
}

# One policy year of one output type, formatted as processing.ipynb wrote it with pandas. The
# label text and, for results, the baseline columns are the same for every scenario of a state, so
# they are formatted once and kept in `fmt` (an environment per state).
format_final <- function(tab, type, py, fmt) {
  key <- paste(type, py)
  f <- fmt[[key]]
  if (is.null(f)) {
    rows <- which(tab$labels$policy_year == py)
    l <- tab$labels[rows, , drop = FALSE]
    vc <- colnames(tab$values)
    if (type == "results") {
      f <- list(rows = rows, pre = paste(l$year, l$age, l$cohort, sep = ","),
                header = paste(c("year", "age", "cohort", vc, "policy_year", "males_diff", "females_diff", "both_diff"),
                               collapse = ","))
    } else {
      f <- list(rows = rows, pre = paste(l$year, l$age, l$cohort, sep = ","),
                header = paste(c("year", "age", "cohort", vc, "policy_year"), collapse = ","))
    }
    f$post <- as.character(py)
    assign(key, f, envir = fmt)
  }
  v <- tab$values[f$rows, , drop = FALSE]
  if (type == "results") {
    if (is.null(f$base)) {  # baseline columns: the same for every scenario (and US tag)
      f$base <- lapply(c(1, 2, 5), function(j) fmt6(v[, j]))
      assign(key, f, envir = fmt)
    }
    base <- f$base
    lines <- paste(f$pre, base[[1]], base[[2]], fmt6(v[, 3]), fmt6(v[, 4]), base[[3]], fmt6(v[, 6]), f$post,
                   fmt6(v[, 1] - v[, 3]), fmt6(v[, 2] - v[, 4]), fmt6(v[, 5] - v[, 6]), sep = ",")
  } else {
    lines <- paste(f$pre, fmt6(v[, 1]), fmt6(v[, 2]), f$post, sep = ",")
  }
  c(f$header, lines)
}

# Tags with the same content share one file: the first is written, the others link to it
# (relative symlinks in the same directory, or hard links).
write_final <- function(tables, st, tags, fmt) {
  for (k in names(tables)) {
    for (py in policy_years) {
      txt <- format_final(tables[[k]], k, py, fmt)
      paths <- file.path(final_dir, st, py, k, paste0(k, "_", tags, ".csv"))
      # A link shares its file with the others, so writing in place would change them all.
      # expand = FALSE: the paths are literal, and wildcard expansion costs a directory scan each.
      unlink(paths, expand = FALSE)
      writeLines(txt, paths[1], useBytes = TRUE)
      for (p in paths[-1]) {
        linked <- switch(link_mode, symlink = file.symlink(basename(paths[1]), p),
                         hard = file.link(paths[1], p), off = FALSE)
        if (!linked) writeLines(txt, p, useBytes = TRUE)
      }
    }
  }
}

# Runs the model for one representative scenario. Returns the raw tables (with --raw-dir), the final
# tables (with --final-dir) and what the US files need from it. `cache` is the state's
# environment: its memo holds what tcp_tables() computes once per state and policy year.
compute_scenario <- function(job, cache) {
  fipscode <- abbr_to_fips(job$state)
  total_tax <- max(0, job$ppp - job$initprice) + job$tax
  if (is.null(cache$memo)) cache$memo <- new.env()
  per_py <- lapply(policy_years, function(py) {
    te <- tax_effectCalculation(initprice = job$initprice, tax = total_tax,
                                startbc = startbc, endyear = endyear, policyYear = py,
                                inidecay = 0.0, cesdecay = 0.2, iniagemod = 1, cesagemod = 1)
    tcp_tables_scenario(fipscode, te$m.initiation.effect, te$m.cessation.effect, py, cache$memo,
                        data_dir = model_inputs)
  })
  types <- setNames(nm = names(value_cols))
  if (is.null(cache$labels)) {
    cache$labels <- lapply(types, function(k) {
      d <- do.call(rbind, lapply(per_py, function(t) t[[k]]$labels))
      rownames(d) <- NULL
      d
    })
  }
  tables <- lapply(types, function(k) {
    list(labels = cache$labels[[k]], values = do.call(rbind, lapply(per_py, function(t) t[[k]]$values)))
  })
  raw <- if (!is.null(raw_dir)) lapply(tables, tcp_table_df) else NULL
  if (!need_final) return(list(raw = raw, final = NULL, part = NULL))
  # The US inputs (part) are only read for the US CSVs.
  if (is.null(final_dir)) return(list(raw = raw, final = tables, part = NULL))
  list(raw = raw, final = tables, part = us_part(job$state, job$tags, tables, cache))
}

# What the US files need from one scenario of a state (its final tables): deaths and lyg, and the
# population-weighted results terms.
us_part <- function(state, tags, tables, cache) {
  part <- list(state = state, tags = tags, deaths = tables$deaths$values, lyg = tables$lyg$values)
  if (!is.null(us_pop)) {
    if (is.null(cache$weights)) cache$weights <- us_row_weights(us_pop[[state]], tables$results$labels)
    # The values update_us_results.py reads back from this state's 6-significant-digit files.
    v <- tables$results$values
    vals <- lapply(setNames(nm = value_cols$results[1:4]), function(cl) signif(v[, cl], 6))
    part$us <- us_terms(vals, cache$weights)
  }
  part
}

if (use_cache) {
  # Results are kept per version of the model code; other versions' entries (and loose files from
  # before this layout) can never be read again, so they are removed.
  code_hash <- text_hash(c(code_hash, deparse(compute_scenario), deparse(value_cols)))
  cache_dir <- file.path(cache_root, code_hash)
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  stale <- setdiff(list.files(cache_root, full.names = TRUE), cache_dir)
  if (length(stale)) {
    unlink(stale, recursive = TRUE)
    message(sprintf("scenario cache: removed %d entries from other model code versions", length(stale)))
  }
}

# Writes one representative's files, from the cache when its key matches. Returns its US inputs
# (part) and whether it was a cache hit.
run_scenario <- function(job, cache) {
  cache_file <- NULL
  saved <- NULL
  if (use_cache) {
    cache_file <- file.path(cache_dir, paste0(scenario_key(job), ".rds"))
    if (file.exists(cache_file)) saved <- readRDS(cache_file)
  }
  hit <- !is.null(saved)
  if (!hit) {
    saved <- compute_scenario(job, cache)
    if (!is.null(cache_file)) {
      # Written under a temporary name and renamed, so a half-written file is never read.
      tmp <- paste0(cache_file, ".", Sys.getpid(), ".tmp")
      saveRDS(saved, tmp)
      file.rename(tmp, cache_file)
    }
  }
  if (!is.null(raw_dir)) {
    for (k in names(saved$raw)) {
      readr::write_csv(saved$raw[[k]], file.path(raw_dir, paste0(job$state, "_", k, "_", rep_tag(job), ".csv")), num_threads = 1)
    }
  }
  if (!is.null(final_dir)) {
    if (is.null(cache$fmt)) cache$fmt <- new.env()
    write_final(saved$final, job$state, job$tags, cache$fmt)
  }
  list(part = saved$part, hit = hit, final = saved$final,
       labels = if (!is.null(saved$final)) lapply(saved$final, `[[`, "labels"))
}

# All of a state's representatives' tables from interp_levels model runs (plus no tax, from their
# baselines). The tax enters the
# model only through the arc price change p = tax / (initprice + tax / 2) (tax_effectCalculation()),
# and every output is a smooth function of p: the runs are at p = 0 and interp_levels
# Chebyshev-Lobatto points up to the state's largest p, and each representative gets the degree
# interp_levels polynomial in p through them. With 4 levels every value of every table, state and
# policy year (2025 inputs) is within 0.0006% of the model's own (experiments/interp_lab.R).
interpolate_chunk <- function(chunk, cache, nodes_only = FALSE) {
  ip <- chunk[[1]]$initprice
  total <- vapply(chunk, function(j) max(0, j$ppp - j$initprice) + j$tax, numeric(1))
  p <- total / (ip + total / 2)
  pmax <- max(p)
  n <- if (pmax > 0) interp_levels else 0L
  pn <- c(0, pmax * (1 - cos(seq_len(n) * pi / n)) / 2)
  run <- function(t) {
    compute_scenario(list(state = chunk[[1]]$state, initprice = ip, ppp = ip, tax = t, tags = character(0)), cache)$final
  }
  # The p = 0 node is no policy: deaths avoided and life-years 0, policy prevalence = baseline,
  # exactly what the model returns for it (checked for every state and policy year: identical
  # files), so it is built from another node's baseline columns instead of run.
  taxes <- pn * ip / (1 - pn / 2)
  nodes <- if (n) c(list(NULL), lapply(taxes[-1], run)) else list(run(0))
  if (n) {
    nodes[[1]] <- lapply(nodes[[2]], function(tab) {
      v <- tab$values
      pol <- grep("_policy$", colnames(v), value = TRUE)
      if (length(pol)) v[, pol] <- v[, sub("_policy$", "_baseline", pol)] else v[] <- 0
      list(labels = tab$labels, values = v)
    })
  }
  W <- if (n) outer(p / pmax, 0:n, `^`) %*% solve(outer(pn / pmax, 0:n, `^`)) else matrix(1, length(p), 1)
  if (nodes_only) return(list(nodes = nodes, W = W))
  interp_jobs(nodes, W)
}

# Every job's tables from the node runs and the weights (W: jobs x nodes).
interp_jobs <- function(nodes, W) {
  lapply(seq_len(nrow(W)), function(j) {
    lapply(setNames(nm = names(nodes[[1]])), function(k) {
      v <- nodes[[1]][[k]]$values * W[j, 1]
      for (i in seq_along(nodes)[-1]) v <- v + nodes[[i]][[k]]$values * W[j, i]
      list(labels = nodes[[1]][[k]]$labels, values = v)
    })
  })
}

# Each policy year's rows of the tables (labels: one data frame per table) and their CSV key
# columns as character. The same for every state, so computed once per process; returning the same
# label objects also lets pack_area()'s layout lookups match them at once.
.py_rows_memo <- new.env()
policy_year_rows <- function(labs) {
  if (!is.null(.py_rows_memo$labs) && identical(.py_rows_memo$labs, labs)) return(.py_rows_memo$split)
  split <- lapply(setNames(nm = as.character(policy_years)), function(py) {
    lapply(labs, function(lab) {
      rows <- which(lab$policy_year == py)
      keys <- intersect(pack_key_columns, names(lab))
      list(rows = rows, labels = as.data.frame(lapply(lab[rows, keys, drop = FALSE], as.character), stringsAsFactors = FALSE))
    })
  })
  .py_rows_memo$labs <- labs
  .py_rows_memo$split <- split
  split
}

# One state's packed fit (pack_area() in lib/coefficients.R) from all its representatives' tables
# (one per job): per policy year and table, the CSV key columns and each job's value columns as the
# CSV files hold them.
# One table's values as the CSVs hold them (digits = 6: 6 significant figures; Inf: as they are),
# for results with the diff columns.
csv_values <- function(k, v, digits) {
  diff_of <- c(males_diff = "males", females_diff = "females", both_diff = "both")
  if (pack_has_kernel()) {  # the same values in one pass (pack_kernel.cpp, R's own fprec())
    d <- if (k == "results") diff_of else character(0)
    # sprintf, not paste0: paste0(character(0), "_x") is "_x".
    out <- .pack_kernel$pack_signif_diff_cpp(v, match(sprintf("%s_baseline", d), colnames(v)), match(sprintf("%s_policy", d), colnames(v)), digits)
    dimnames(out) <- list(rownames(v), c(colnames(v), names(d)))
    return(out)
  }
  if (k == "results") {
    v <- cbind(v, males_diff = v[, "males_baseline"] - v[, "males_policy"],
               females_diff = v[, "females_baseline"] - v[, "females_policy"],
               both_diff = v[, "both_baseline"] - v[, "both_policy"])
  }
  if (is.finite(digits)) signif(v, digits) else v
}

# Per policy year and table, the CSV key columns and each job's values (csv_values()).
csv_tables <- function(job_tables, digits) {
  types <- setNames(nm = names(value_cols))
  split <- policy_year_rows(lapply(job_tables[[1]], `[[`, "labels"))
  lapply(setNames(nm = as.character(policy_years)), function(py) {
    lapply(types, function(k) {
      sp <- split[[py]][[k]]
      list(labels = sp$labels, values = lapply(job_tables, function(f) csv_values(k, f[[k]]$values[sp$rows, , drop = FALSE], digits)))
    })
  })
}

# The values of table columns at cells (rows, jobs) of interpolated tables, in interp_jobs()'s
# arithmetic (so the same doubles; pack_interp_cells_cpp()). vals: per node the table's values
# matrix; cn a column or, for a *_diff column of results, baseline - policy; digits as signif().
interp_cells <- function(vals, W, rows, jobs, cn, digits = Inf) {
  col <- function(x) match(x, colnames(vals[[1]])) - 1L
  d <- csv_diff_of[cn]
  if (is.na(d)) return(.pack_kernel$pack_interp_cells_cpp(vals, W, rows, jobs, col(cn), -1L, digits))
  .pack_kernel$pack_interp_cells_cpp(vals, W, rows, jobs, col(paste0(d, "_baseline")), col(paste0(d, "_policy")), digits)
}
csv_diff_of <- c(males_diff = "males", females_diff = "females", both_diff = "both")

# The CSV values of a state's jobs for the display fixes (pack_fix_area()'s refs) from its node runs
# (nodes, with the p = 0 node; W: jobs x nodes): the node tables (each job's values approximately
# nodes %*% t(W)), and exact cells as csv_values() prints interp_jobs()'s tables.
state_fix_refs <- function(nodes, W) {
  types <- setNames(nm = names(nodes[[1]]))
  vals <- lapply(types, function(k) lapply(nodes, function(n) n[[k]]$values))
  split <- policy_year_rows(lapply(nodes[[1]], `[[`, "labels"))
  function(g, t) {
    rows <- split[[g]][[t]]$rows
    cols <- colnames(vals[[t]][[1]])
    list(labels = split[[g]][[t]]$labels, W = W, vals = vals[[t]], rows = rows,
         columns = function(cns) {
           d <- csv_diff_of[cns]
           list(a = match(ifelse(is.na(d), cns, paste0(d, "_baseline")), cols) - 1L,
                b = ifelse(is.na(d), 0L, match(paste0(d, "_policy"), cols)) - 1L)
         },
         exact = function(i, j, cns) lapply(setNames(nm = cns), function(cn) interp_cells(vals[[t]], W, rows[i], j, cn, 6)))
  }
}

pack_state_tables <- function(st, chunk, finals, W = NULL, ni = NULL) {
  tags <- unlist(lapply(chunk, `[[`, "tags"))
  job <- rep(seq_along(chunk), lengths(lapply(chunk, `[[`, "tags")))
  o <- order(tags, method = "radix")
  types <- setNames(nm = names(value_cols))
  # As the CSVs print them (6 significant figures); node runs (W) are not CSV values: kept as they are.
  tables <- csv_tables(finals, if (is.null(W)) 6 else Inf)
  pack <- pack_area(tables, lapply(types, function(k) tags[o]), lapply(types, function(k) job[o] - 1L), coef_opts)
  # Fitted over the interpolation nodes (finals = the node runs; W = each job's weights on them):
  # a job's values are W[job, ] %*% the node values, so its basis is W %*% the nodes' basis.
  if (!is.null(W)) {
    for (g in names(pack$groups)) for (k in names(pack$groups[[g]])) {
      f <- pack$groups[[g]][[k]]
      f$V <- matrix(pack_f32(W %*% f$V), nrow(W), ncol(f$V))
      f$jobs <- nrow(W)
      pack$groups[[g]][[k]] <- f
    }
  }
  if (coef_fix) pack <- pack_fix_area(pack, state_fix_refs(ni$nodes, ni$W), coef_opts)
  pack$state <- st
  pack$results_labels <- lapply(tables, function(t) t$results$labels)
  pack
}

# Each chunk holds scenarios from a single state so the state's inputs, baseline and population
# weights are computed once per chunk. By default chunks are sized to give each worker about three,
# and the largest are scheduled first to balance the workers.
if (chunk_size <= 0) chunk_size <- max(1, ceiling(length(jobs) / (workers * 3)))
# Coefficients are fitted over all of a state's scenarios, so each state is one chunk.
if (!is.null(coef_dir)) chunk_size <- .Machine$integer.max
by_state <- split(jobs, sapply(jobs, `[[`, "state"))
chunks <- unlist(lapply(by_state, function(js) {
  split(js, ceiling(seq_along(js) / chunk_size))
}), recursive = FALSE)
chunks <- chunks[order(-lengths(chunks))]

message(sprintf("%d states, %d scenarios x %d policy years, %d chunks, %d workers, %s, cache %s, links %s",
                length(states), length(jobs), length(policy_years), length(chunks), workers,
                if (use_kernel()) "compiled kernel" else "R implementation",
                if (use_cache) "on" else "off", link_mode))
# The worker functions compiled here, once, rather than by the JIT in every forked worker (the lib
# files are already compiled: source_compiled()).
for (f in c("compute_scenario", "run_scenario", "interpolate_chunk", "interp_jobs", "pack_state_tables", "policy_year_rows", "csv_tables", "us_part")) assign(f, compiler::cmpfun(get(f)))
t_start <- Sys.time()
# Persistent forked workers handed one chunk at a time (load balanced). Unlike
# mclapply(mc.preschedule = FALSE), which forks a new process per chunk, a worker reuses its
# memory from chunk to chunk: ~4x fewer page faults and ~1.5 s faster for the full grid.
run_chunks <- function(chunks, f) {
  if (workers <= 1 || .Platform$OS.type != "unix") return(lapply(chunks, function(ch) try(f(ch), silent = TRUE)))
  cl <- parallel::makeForkCluster(min(workers, length(chunks)))
  on.exit(parallel::stopCluster(cl))
  parallel::parLapplyLB(cl, chunks, function(ch) try(f(ch), silent = TRUE), chunk.size = 1)
}
res <- run_chunks(chunks, function(chunk) {
  t0 <- Sys.time()
  cache <- new.env()
  parts <- list()
  layout <- NULL
  hits <- 0
  finals <- list()
  runs <- length(chunk)
  W <- NULL
  ni <- NULL  # node runs and each job's weights on them (interpolate_chunk())
  if (use_interp) {
    ni <- interpolate_chunk(chunk, cache, nodes_only = TRUE)
    if (coef_basis == "nodes") {
      # The p = 0 node is no change (every fitted value is 0 there), so only the others are fitted.
      keep <- if (length(ni$nodes) > 1) -1L else 1L
      finals <- ni$nodes[keep]
      W <- ni$W[, keep, drop = FALSE]
    } else {
      finals <- interp_jobs(ni$nodes, ni$W)
    }
    runs <- if (all(vapply(chunk, function(j) max(0, j$ppp - j$initprice) + j$tax, 0) == 0)) 1L else interp_levels
    chunk_jobs <- list()
  } else {
    chunk_jobs <- chunk
  }
  for (job in chunk_jobs) {
    r <- run_scenario(job, cache)
    hits <- hits + r$hit
    if (!is.null(coef_dir)) finals[[length(finals) + 1]] <- r$final
    p <- r$part
    if (is.null(p)) next
    if (is.null(layout)) layout <- r$labels
    else if (!identical(layout, r$labels)) stop("output layout differs within ", job$state)
    parts[[length(parts) + 1]] <- p
  }
  # Without interpolation every job is its own node.
  if (coef_fix && is.null(ni) && length(finals)) ni <- list(nodes = finals, W = diag(length(finals)))
  # For the US fixes the main process rebuilds the US CSVs' values from the states' scenarios: it
  # gets the node runs and weights (interp_jobs() there gives the same values), not every job's
  # tables (~4x the size).
  us_src <- NULL
  if (coef_fix && is.null(final_dir) && !is.null(ni)) {
    layout <- lapply(ni$nodes[[1]], `[[`, "labels")
    us_src <- list(state = chunk[[1]]$state, tags = lapply(chunk, `[[`, "tags"), W = ni$W,
                   nodes = lapply(ni$nodes, function(n) lapply(n, `[[`, "values")))  # labels: layout
    if (!is.null(us_pop)) us_src$weights <- us_row_weights(us_pop[[chunk[[1]]$state]], layout$results)
  }
  pack <- if (!is.null(coef_dir)) pack_state_tables(chunk[[1]]$state, chunk, finals, W, ni)
  # The population weights pack_write() stores, on the state's static results rows.
  if (!is.null(us_src) && !is.null(us_pop)) {
    us_src$union_labels <- pack$static$results$labels
    us_src$union_weights <- us_row_weights(us_pop[[chunk[[1]]$state]], us_src$union_labels)
  }
  list(n = length(chunk), runs = runs, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")),
       parts = parts, layout = layout, hits = hits, pack = pack, us_src = us_src)
})

failed <- vapply(res, function(r) inherits(r, "try-error") || is.null(r), logical(1))
if (any(failed)) {
  for (i in which(failed)) message("FAILED chunk ", names(chunks)[i], ": ", as.character(res[[i]]))
  quit(status = 1)
}
wall <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
busy <- sum(sapply(res, `[[`, "secs"))
packs <- Filter(Negate(is.null), lapply(res, `[[`, "pack"))
message(sprintf("model + state files: %d scenarios (%d model runs%s) in %.1fs wall, %.1f worker-seconds, %.1f scenarios/s, %d from cache",
                length(jobs), sum(sapply(res, `[[`, "runs")), if (use_interp) sprintf(", %d tax levels per state", interp_levels) else "",
                wall, busy, length(jobs) / wall, sum(sapply(res, `[[`, "hits"))))

us_from_parts <- !is.null(final_dir) || (coef_fix && !is.null(coef_dir))
if (us_from_parts) {
  # US files, from the workers' returned values: deaths and lyg are the state tables added in
  # sorted state order with missing values counting as 0 (DataFrame.add(fill_value = 0) in
  # processing.ipynb); results are population weighted as update_us_results.py does.
  t0 <- Sys.time()
  layout <- res[[1]]$layout
  for (r in res) if (!identical(r$layout, layout)) stop("output layout differs between states")
  parts <- unlist(lapply(res, `[[`, "parts"), recursive = FALSE)
  us_src <- Filter(Negate(is.null), lapply(res, `[[`, "us_src"))
  rm(res)
  part_of <- new.env()
  for (i in seq_along(parts)) for (tag in parts[[i]]$tags) assign(paste(parts[[i]]$state, tag), i, envir = part_of)
  tags <- if (length(parts)) sort(unique(unlist(lapply(parts, `[[`, "tags"))), method = "radix")
  if (length(us_src)) {
    names(us_src) <- vapply(us_src, `[[`, "", "state")
    tags <- sort(unique(unlist(lapply(us_src, `[[`, "tags"))), method = "radix")
  }
  add_fill <- function(a, b) {
    if (!anyNA(a) && !anyNA(b)) return(a + b)
    s <- a + b
    s[is.na(a) & !is.na(b)] <- b[is.na(a) & !is.na(b)]
    s[!is.na(a) & is.na(b)] <- a[!is.na(a) & is.na(b)]
    s
  }
  # The US tables of one tag from its states' parts (part_for(state, tag)), as the US CSVs.
  # ordered = FALSE: results rows in lay's order (as the terms), not the US files'.
  us_tables <- function(tag, part_for = function(st, tag) parts[[get(paste(st, tag), envir = part_of)]], lay = layout, ordered = TRUE) {
    ps <- lapply(states, part_for, tag = tag)
    out <- list()
    for (k in c("deaths", "lyg")) {
      m <- ps[[1]][[k]]
      for (p in ps[-1]) m <- add_fill(m, p[[k]])
      out[[k]] <- list(labels = lay[[k]], values = m)
    }
    if (!is.null(us_pop)) {
      terms <- us_fold(lapply(ps, `[[`, "us"))
      if (ordered) {
        us <- us_results_table(terms, lay$results)
        out$results <- list(labels = us[c("year", "age", "cohort", "policy_year")],
                            values = as.matrix(us[value_cols$results]))
      } else {
        out$results <- list(labels = lay$results, values = us_results_values(terms)[, value_cols$results, drop = FALSE])
      }
    }
    out
  }
  check_done <- function(done, what) {
    bad <- !vapply(done, function(d) !inherits(d, "try-error"), logical(1))
    if (any(bad)) stop(what, " failed: ", as.character(done[which(bad)[1]]))
  }
  if (!is.null(final_dir)) {
    us_fmt <- new.env()  # label and baseline text, shared by every US tag (each worker keeps a copy)
    check_done(mclapply(tags, function(tag) { write_final(us_tables(tag), "US", tag, us_fmt); TRUE },
                        mc.cores = workers), "US files")
  }
  if (!is.null(final_dir)) {
    message(sprintf("US files (%s): %.1fs", if (is.null(us_pop)) "deaths, lyg; no --population-csv so no results" else "deaths, lyg, results",
                    as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}

if (!is.null(coef_dir)) {
  # The packed files hold the states; the TCP tool builds the US from them (deaths and lyg summed,
  # results weighted by the population weights stored with them, rows in the US files' order).
  t0 <- Sys.time()
  names(packs) <- vapply(packs, `[[`, "", "state")
  packs <- packs[sort(names(packs), method = "radix")]
  ref <- packs[[1]]
  us <- list(mode = "none")
  if (coef_fix && is.null(us_pop)) stop("grid.coef_fix needs inputs.population_csv (the US results)")
  if (!is.null(us_pop)) {
    union_labels <- ref$static$results$labels
    us <- list(mode = "derived",
               weights = lapply(packs, function(p) {
                 x <- if (exists("us_src")) us_src[[p$state]]  # from the worker when it is on these rows
                 if (!is.null(x$union_weights) && identical(x$union_labels, union_labels)) x$union_weights
                 else us_row_weights(us_pop[[p$state]], union_labels)
               }),
               order = lapply(setNames(nm = as.character(policy_years)), function(py) {
                 list(results = us_results_order(ref$results_labels[[py]][ref$groups[[py]]$results$layout$keep, , drop = FALSE]))
               }))
    if (coef_fix) {
      # The US CSVs' values per tag (as the CSV path builds them), then per policy year the fixes
      # that give the US the browser builds from the states the same text.
      table_tags <- lapply(setNames(nm = names(value_cols)), function(k) sort(unique(unlist(lapply(packs, function(p) p$tags[[k]]))), method = "radix"))
      for (k in names(table_tags)) if (!identical(table_tags[[k]], tags)) stop("US tags differ from the states' for ", k)
      # Each state's job (row of its W) for every US tag.
      tag_job <- lapply(us_src, function(x) {
        j <- integer(length(tags))
        for (i in seq_along(x$tags)) j[match(x$tags[[i]], tags)] <- i
        if (any(j == 0L)) stop("US tags missing in ", x$state)
        j
      })
      rc <- value_cols$results[1:4]  # the columns update_us_results.py reads from the states
      sex_of <- function(cl) if (startsWith(cl, "males")) "male" else "female"
      # Run in pack_write()'s task for each group's file: this policy year's rows only.
      us$fix <- function(g) {
        rows <- lapply(layout, function(l) which(as.character(l$policy_year) == g))
        node_m <- function(x, k, r, cn) matrix(vapply(x$nodes, function(v) v[[k]][r, cn], numeric(length(r))), length(r))
        # Every row and tag, to within rounding (the CSV path's 6 significant figures of the
        # states' results, then of the US): each state's jobs (nodes %*% t(W)), summed over the
        # states for every tag (pack_us_accumulate_cpp()).
        sum_states <- function(k, Xs, w = NULL, na_skip = FALSE) {
          .pack_kernel$pack_us_accumulate_cpp(unname(Xs), unname(lapply(states, function(st) tag_job[[st]] - 1L)), w, length(tags), na_skip)
        }
        us_approx <- function(k) {
          r <- rows[[k]]
          if (k != "results") {
            return(lapply(setNames(nm = value_cols[[k]]), function(cn) {
              sum_states(k, lapply(states, function(st) node_m(us_src[[st]], k, r, cn) %*% t(us_src[[st]]$W)), na_skip = TRUE)
            }))
          }
          acc <- list()
          for (cl in rc) {
            # A row's values are missing in every node or none, so its weight is per row.
            parts <- lapply(states, function(st) {
              x <- us_src[[st]]
              n <- node_m(x, k, r, cl)
              p <- x$weights[[sex_of(cl)]][r]
              ok <- !is.na(p) & p > 0 & !is.na(n[, 1])
              p[!ok] <- 0
              n[!ok, ] <- 0
              list(v = n %*% t(x$W), p = p)
            })
            acc[[cl]] <- sum_states(k, lapply(parts, `[[`, "v"), lapply(parts, `[[`, "p"))
            acc[[paste(cl, "w")]] <- Reduce(`+`, lapply(parts, `[[`, "p"), 0)
          }
          # den: per row (num is 0 where it is 0)
          ratio <- function(num, den) num / ifelse(den > 0, den, 1)
          out <- lapply(setNames(nm = rc), function(cl) ratio(acc[[cl]], acc[[paste(cl, "w")]]))
          out$both_baseline <- ratio(acc$males_baseline + acc$females_baseline, acc[["males_baseline w"]] + acc[["females_baseline w"]])
          out$both_policy <- ratio(acc$males_policy + acc$females_policy, acc[["males_policy w"]] + acc[["females_policy w"]])
          for (sx in c("males", "females", "both")) out[[paste0(sx, "_diff")]] <- out[[paste0(sx, "_baseline")]] - out[[paste0(sx, "_policy")]]
          lapply(out, function(m) { m[is.na(m)] <- 0; m })
        }
        approx_memo <- list()
        # Single cells exactly as the US CSVs: us_tables() of us_part()s of interp_jobs() tables.
        us_exact <- function(k, i, j, cns) {
          if (!length(i)) return(lapply(setNames(nm = cns), function(cn) numeric(0)))
          r <- rows[[k]][i]
          cells <- function(x, st, cols, f = identity) {
            matrix(vapply(cols, function(cn) f(interp_cells(lapply(x$nodes, `[[`, k), x$W, r, tag_job[[st]][j], cn)), numeric(length(r))),
                   length(r), length(cols), dimnames = list(NULL, cols))
          }
          if (k != "results") {
            m <- NULL
            for (st in states) {
              v <- cells(us_src[[st]], st, value_cols[[k]])
              m <- if (is.null(m)) v else add_fill(m, v)
            }
          } else {
            terms <- lapply(states, function(st) {
              x <- us_src[[st]]
              v <- cells(x, st, rc, function(y) signif(y, 6))
              us_terms(lapply(setNames(nm = rc), function(cl) v[, cl]), lapply(x$weights, function(w) w[r]))
            })
            m <- us_results_values(us_fold(terms))[, value_cols$results, drop = FALSE]
          }
          v <- csv_values(k, m, 6)
          lapply(setNames(nm = cns), function(cn) v[, cn])
        }
        refs <- list(labels = Map(function(l, r) l[r, , drop = FALSE], layout, rows[names(layout)]),
                     approx = function(k, i, cns) {
                       if (is.null(approx_memo[[k]])) approx_memo[[k]] <<- us_approx(k)
                       approx_memo[[k]][cns]
                     },
                     exact = us_exact)
        pack_us_fixes(packs, g, refs, table_tags, weights, coef_opts)
      }
      weights <- us$weights
    }
  }
  summary <- pack_write(coef_dir, packs, setNames(as.list(names(value_cols)), names(value_cols)), us, TRUE, coef_opts,
                        source = "tcp-model-code R-fast/run_tax_grid.R")
  for (type in names(summary)) {
    s <- summary[[type]]
    message(sprintf("packed %-7s %s%% of values within target, largest error %.3f%%, rank %d-%d (mean %.2f)%s",
                    type, format(s$pctSig4), 100 * s$maxRelativeError, s$rankMin, s$rankMax, s$rankMean,
                    if (coef_fix) sprintf(", %d display fixes (%.0f KB)", s$fixes, s$fixBytes / 1e3) else ""))
  }
  sizes <- file.size(list.files(coef_dir, full.names = TRUE, recursive = TRUE))
  message(sprintf("packed files: %d, %.2f MB, %.1fs", length(sizes), sum(sizes) / 1e6,
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
