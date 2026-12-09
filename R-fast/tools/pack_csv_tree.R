# Packs a policy's CSV tree for the TCP tool into the packed format of lib/coefficients.R:
#   <src>/<area>/[<group>/]<table>/<prefix>_<tag>.csv
# e.g. taxes/2.0.4/CA/2030/results/results_8.00_t1.00.csv, airlaws/2.0.1/CA/results/results_w1_...csv,
# ns/1.0.1/US/2040/smoking_prevalence/sp_overall_real.csv. Areas are the two-letter folders; groups
# are four-digit folders under an area, when there are any (one group, "all", otherwise); tables are
# the folders below. Tags whose files are identical in every group (the same model run) are read
# once. run_tax_grid.R writes taxes in this format directly (grid.coef_dir).
#
# The US is packed like a state (--us=stored, the default), or, for taxes, left for the browser to
# build from the states with the population weights from inputs.population_csv (--us=derived; the
# US files, when the tree has them, give the order of the US rows).
#
# usage: Rscript R-fast/tools/pack_csv_tree.R --src=<csv tree> --out=<folder> [--us=stored|derived|none]
#          [--areas=AK,CA] [--groups=2026,2040] [--population-csv=<file>] [--max-year=2100]
#          [--workers=8] [--target=csv|display] [--coef-hit-rate=0.995] [--coef-max-rel=0.005]
#          [--coef-rel-tol=5e-5] [--coef-series-floor=5e-5] [--coef-family-floor=1e-5] [--coef-zero-floor=1e-4]
#          [--coef-strict=1e-3]
#          [--coef-correct-px=0.0025] [--group-column=policy_year]
#   --target=display packs to what the app shows (pack_display_opts()) instead of the CSVs' printed
#   digits (csv, the default); the floors override its defaults.
#   --coef-correct-px: display target, deaths / lyg corrected to the tool's displayed digits with
#   lines within px / 2 of their height (0: patches instead).
#   --population-csv defaults to inputs.population_csv in R-fast/config.yml.
fast_dir <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))))
source(file.path(fast_dir, "lib", "packages.R"))
use_packages(c("vroom", "yaml", "jsonlite", "matrixStats"))
suppressMessages(library(parallel))
source(file.path(fast_dir, "lib", "config.R"))
source(file.path(fast_dir, "lib", "us_results.R"))
source(file.path(fast_dir, "lib", "coefficients.R"))

settings <- read_settings(file.path(fast_dir, "config.yml"))
src <- normalizePath(settings$get("pack", "src", type = "path", required = TRUE))
out <- settings$get("pack", "out", type = "path", required = TRUE)
us_mode <- settings$get("pack", "us", default = "stored")
if (!us_mode %in% c("stored", "derived", "none")) stop("--us must be stored, derived or none")
workers <- settings$get("pack", "workers", type = "int", default = min(8, detectCores(), na.rm = TRUE))
target <- settings$get("pack", "target", default = "csv")
if (!target %in% c("csv", "display")) stop("--target must be csv or display")
opts <- if (target == "display") pack_display_opts() else pack_default_opts
opts$workers <- workers
opts$max_year <- settings$get("pack", "max_year", type = "int", default = opts$max_year)
opts$hit_rate <- settings$get("pack", "coef_hit_rate", type = "nums", default = opts$hit_rate)
opts$max_rel <- settings$get("pack", "coef_max_rel", type = "nums", default = opts$max_rel)
opts$rel_tol <- settings$get("pack", "coef_rel_tol", type = "nums", default = opts$rel_tol)
opts$series_floor <- settings$get("pack", "coef_series_floor", type = "nums", default = opts$series_floor)
opts$strict <- settings$get("pack", "coef_strict", type = "nums", default = opts$strict)
opts$family_floor <- settings$get("pack", "coef_family_floor", type = "nums", default = opts$family_floor)
opts$zero_floor <- settings$get("pack", "coef_zero_floor", type = "nums", default = opts$zero_floor)
opts$correct_px <- settings$get("pack", "coef_correct_px", type = "nums", default = opts$correct_px)

subdirs <- function(d) list.dirs(d, full.names = FALSE, recursive = FALSE)
all_areas <- sort(grep("^[A-Z]{2}$", subdirs(src), value = TRUE), method = "radix")
areas <- settings$get("pack", "areas", type = "chrs", default = all_areas)
pack_areas <- if (us_mode == "stored") areas else setdiff(areas, "US")
first <- file.path(src, pack_areas[1])
group_dirs <- grep("^[0-9]{4}$", subdirs(first), value = TRUE)
groups_in_path <- length(group_dirs) > 0
# --group-column=policy_year: groups are the values of a key column (one file per policy year with
# every area, as for taxes), when the tree has no group folders.
group_column <- settings$get("pack", "group_column", default = NA)
if (groups_in_path) group_column <- NA
group_dir <- function(area, g) if (groups_in_path) file.path(src, area, g) else file.path(src, area)
groups <- if (groups_in_path) settings$get("pack", "groups", type = "chrs", default = group_dirs) else "all"
table_names <- sort(subdirs(group_dir(pack_areas[1], groups[1])), method = "radix")
prefixes <- lapply(setNames(nm = table_names), function(t) {
  p <- unique(sub("_.*$", "", list.files(file.path(group_dir(pack_areas[1], groups[1]), t), "\\.csv$")))
  if (length(p) != 1) stop("table ", t, " has files with different prefixes: ", paste(p, collapse = ", "))
  p
})
csv_path <- function(area, g, t, tag) file.path(group_dir(area, g), t, paste0(prefixes[[t]], "_", tag, ".csv"))

read_table <- function(path) {
  # Text kept as written (na = none): keys such as policy_year "NA" must round-trip.
  d <- as.data.frame(vroom::vroom(path, delim = ",", col_types = vroom::cols(.default = "c"), na = character(),
                                  progress = FALSE, num_threads = 1, altrep = FALSE))
  keys <- intersect(pack_key_columns, names(d))
  vals <- setdiff(names(d), keys)
  m <- suppressWarnings(matrix(as.numeric(as.matrix(d[vals])), nrow(d), length(vals), dimnames = list(NULL, vals)))
  u <- vapply(d[vals], pack_ulp, numeric(nrow(d)))
  u <- matrix(u, nrow(d), length(vals), dimnames = list(NULL, vals))
  list(labels = d[keys], values = m, ulp = u)
}
if (!is.na(group_column)) {
  t1 <- table_names[1]
  f1 <- list.files(file.path(group_dir(pack_areas[1], "all"), t1), "\\.csv$", full.names = TRUE)[1]
  g1 <- read_table(f1)$labels[[group_column]]
  if (is.null(g1)) stop("--group-column: ", t1, " has no column ", group_column)
  groups <- sort(unique(g1), method = "radix")
}
# One group's rows of a table read from a CSV (all rows without --group-column).
group_rows <- function(x, g) {
  if (is.na(group_column)) return(x)
  k <- x$labels[[group_column]] == g
  list(labels = x$labels[k, , drop = FALSE], values = x$values[k, , drop = FALSE], ulp = x$ulp[k, , drop = FALSE])
}

pack_one_area <- function(area) {
  tables <- list()
  tags <- list()
  tag_job <- list()
  for (t in table_names) {
    tt <- lapply(groups, function(g) sort(sub("\\.csv$", "", sub(paste0("^", prefixes[[t]], "_"), "", list.files(file.path(group_dir(area, g), t), "\\.csv$"))), method = "radix"))
    for (x in tt[-1]) if (!identical(x, tt[[1]])) stop(area, " ", t, ": groups have different tags")
    tg <- tt[[1]]
    # Tags with identical files in every group are one job.
    sig <- vapply(tg, function(tag) paste(unname(tools::md5sum(vapply(groups, function(g) csv_path(area, g, t, tag), ""))), collapse = ""), "")
    job_sig <- unique(sig)
    reps <- tg[match(job_sig, sig)]
    tags[[t]] <- tg
    tag_job[[t]] <- match(sig, job_sig) - 1L
    whole <- if (!is.na(group_column)) lapply(reps, function(tag) read_table(csv_path(area, "all", t, tag)))
    for (g in groups) {
      d <- if (is.null(whole)) lapply(reps, function(tag) read_table(csv_path(area, g, t, tag))) else lapply(whole, group_rows, g)
      for (x in d[-1]) if (!identical(x$labels, d[[1]]$labels)) stop(area, " ", g, " ", t, ": tags have different rows")
      tables[[g]][[t]] <- list(labels = d[[1]]$labels, values = lapply(d, `[[`, "values"), ulp = lapply(d, `[[`, "ulp"))
    }
  }
  pack_area(tables, tags, tag_job, opts)
}

t0 <- Sys.time()
res <- mclapply(setNames(nm = pack_areas), function(a) tryCatch(pack_one_area(a), error = function(e) e),
                mc.cores = workers, mc.preschedule = FALSE)
bad <- vapply(res, function(r) inherits(r, "error") || inherits(r, "try-error"), logical(1))
if (any(bad)) stop("packing ", names(res)[which(bad)[1]], " failed: ", conditionMessage(res[[which(bad)[1]]]))
message(sprintf("%d areas x %d groups x %d tables read and fitted: %.1fs", length(pack_areas), length(groups),
                length(table_names), as.numeric(difftime(Sys.time(), t0, units = "secs"))))

us <- list(mode = us_mode)
if (us_mode == "derived") {
  population_csv <- settings$get("inputs", "population_csv", type = "path", required = TRUE)
  if (!all(c("results", "deaths", "lyg") %in% table_names)) stop("--us=derived needs results, deaths and lyg tables")
  pop <- load_us_population(population_csv)
  union_labels <- res[[1]]$static$results$labels
  if (is.null(union_labels)) stop("--us=derived needs static results baselines")
  us$weights <- lapply(setNames(nm = pack_areas), function(st) us_row_weights(pop[[st]], union_labels))
  # The US rows' order: from the US files when the tree has them, else as us_results.R sorts them.
  us$order <- lapply(setNames(nm = groups), function(g) lapply(setNames(nm = table_names), function(t) {
    f <- res[[1]]$groups[[g]][[t]]
    lab <- read_table(csv_path(pack_areas[1], g, t, res[[1]]$tags[[t]][1]))$labels[f$layout$keep, , drop = FALSE]
    us_tags <- res[[1]]$tags[[t]][1]
    us_file <- csv_path("US", g, t, us_tags)
    if (file.exists(us_file)) {
      u <- read_table(us_file)$labels
      u <- u[as.integer(u$year) <= opts$max_year, , drop = FALSE]
      o <- match(do.call(paste, u), do.call(paste, lab))
      if (anyNA(o) || length(o) != nrow(lab) || anyDuplicated(o)) stop("US ", t, " ", g, " rows differ from the states'")
      o
    } else if (t == "results") {
      us_results_order(lab)
    } else {
      seq_len(nrow(lab))
    }
  }))
}

stats <- pack_write(out, res, prefixes, us, groups_in_path, opts, group_column = if (!is.na(group_column)) group_column,
                    source = paste("tcp-model-code R-fast/tools/pack_csv_tree.R", src))
for (t in names(stats)) {
  s <- stats[[t]]
  message(sprintf("%-20s %s%% of values within target, largest error %.4f%%, rank %d-%d (mean %.2f), %d patched series (%d values)",
                  t, format(s$pctSig4), 100 * s$maxRelativeError, s$rankMin, s$rankMax, s$rankMean, as.integer(s$patches), as.integer(s$patchValues)))
}
sizes <- file.size(list.files(out, full.names = TRUE, recursive = TRUE))
message(sprintf("%s: %d files, %.2f MB (%.1fs)", out, length(sizes), sum(sizes) / 1e6, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
