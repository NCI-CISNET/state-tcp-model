# Writes TCP tool policy results in the packed format the TCP tool reads (tcp-tool
# src/utils/coefficientData.js, docs/data/policy-coefficients.md), for any policy whose results are
# a set of scenario CSVs per area: {area}/[{group}/]{table}/{prefix}_{tag}.csv (taxes: group =
# policy year; airlaws, t21, tcexp, ghw: no group; ns: group = policy year). One file per group
# holds every area, table and tag; a common file holds the values that do not change with the tag
# (baselines), once per area, and for taxes the population weights the browser uses to build the US.
#
# Columns. Each table's value columns are split as follows. For each X with X_baseline and
# X_policy, X_diff (the CSV's, else baseline - policy) is fitted and X_policy is rebuilt as
# X_baseline - X_diff, keeping small diffs accurate. X_baseline is "static" when it is the same for
# every tag of the area (and in every group that has the row): stored once in the common file;
# otherwise it is fitted. Every other value column is fitted.
#
# Fitting. Within one area, group and table, each fitted value's change under scenario k is
#   x(k) = s * sum_j c_j * v_j(k)          (j = 1 .. rank)
# v: the area's scenario basis (top right singular vectors over its distinct scenarios, float32;
# tags with identical files share one), s = 2^(e * q_scale), and c: integers times q_coef. The rank
# is the smallest that reproduces at least hit_rate of the values to 4 significant figures
# (relative error <= 5e-5) with none off by more than max_rel, checked with the stored numbers;
# values below 1e-12 x the table's largest count as 0. Rows after max_year are dropped (the tool's
# charts end at 2100).
#
# Integers are zigzag LEB128 varints of their differences (order_scale / order_coef-th) along each
# series (one policy year's cohort, or age group of a non-numeric cohort, over consecutive years),
# so smooth curves cost about a byte per number before gzip. Areas are written in order of mean
# baseline, and each area's e and c_j may instead be stored as the residual against the same
# component of an earlier, similar area (header areas[].tables[t].ref: per component, that area's
# index or -1). A table whose scenarios differ greatly in size may use a finer coefficient step
# (areas[].tables[t].qCoef, else quant.coef). Static values are a sign mask and log2|x| / q_fine. Rows are encoded in series
# order; each table's CSV row order is kept as runs [start, length] of series-order indices.
#
# Files under the output folder (gzip data; the app gunzips by the magic bytes, so it works whether
# or not the server also sends Content-Encoding: gzip):
#   manifest.json
#   {group}.gz       every area of one group: "TCPP", uint32 LE header length, JSON header, then the sections it lists
#                    ({name: [offset, length]} from the end of the header): mask (fitted value
#                    changes with the tag or not; first differences), scale (e), coef (c), basis
#                    (v, float32 LE, jobs x rank, by job). Order in a section: area (file order),
#                    table, then (coef) component, fitted column, series.
#   common.gz        same container: static values per area, table, column, series (sections
#                    staticSign, staticLog), and for a derived US the population weights by sex on
#                    the results rows (weightSign, weightLog).
#   Display target only (pack_display_opts()): group files have a patch section (per area and table:
#   count, then per patched scenario series the series id step, scenario, step's power of two (4096:
#   all 0) and the residuals as 2nd differences, added after the fit), and quant.zero: a scenario's
#   series whose values all stay below zero x the largest row scale of the series decodes as 0.
# The US is either stored like a state or (taxes) derived in the browser from the states: deaths
# and lyg summed, results weighted by population, as us_results.R computes them.
# Derived rows (format 5; header tables[t].derived, areas[].tables[t].derived when an area
# differs): rows the browser rebuilds from other decoded rows instead of reading them.
#   sum: a count table's 18-99 series = 18-24 + 25-44 + 45-64 + 65p (rows exact to 1e-5 relative).
#   le:  a cohort's cumulative life-years gained = cumsum(Δ deaths avoided x LE), since the model's
#        YLL = SAD x NS.LE. LE (scenario-independent, read off the data as ΔLYG / ΔDA of the
#        scenario with the largest |ΔDA|) is stored once per area as static columns "le:<column>"
#        of the lyg table in common.gz; tables[t].leFrom names the deaths table and columns.
# The packer rebuilds the derived rows from what the browser decodes (pack_fit's R) and keeps them
# stored for an area where they miss the accuracy target (pack_area tries all, sums only, none).

pack_sig4 <- 5e-5

# Compiled helpers (pack_kernel.cpp): pack_fit()'s scoring and pack_encode_table()'s cost, the same
# results as the R code below, which is used when they are not loaded (pack_load_kernel()).
.pack_kernel <- new.env()
pack_load_kernel <- function(cpp_path, cache_dir = tools::R_user_dir("tcp_fast", "cache")) {
  ok <- tryCatch({
    old <- Sys.getenv("PKG_CXXFLAGS")
    Sys.setenv(PKG_CXXFLAGS = paste(old, "-ffp-contract=off"))  # no fused multiply-adds: R's rounding
    on.exit(Sys.setenv(PKG_CXXFLAGS = old), add = TRUE)
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    Rcpp::sourceCpp(cpp_path, env = .pack_kernel, cacheDir = cache_dir)
    TRUE
  }, error = function(e) {
    message("pack_kernel.cpp could not be compiled, using R: ", conditionMessage(e))
    FALSE
  })
  invisible(ok)
}
pack_has_kernel <- function() exists("pack_score_cpp", envir = .pack_kernel, inherits = FALSE)
pack_cost <- function(d) if (pack_has_kernel()) .pack_kernel$pack_cost_cpp(d) else sum(log2(1 + abs(d)))
pack_cost_diff <- function(a, b) if (pack_has_kernel()) .pack_kernel$pack_cost_diff_cpp(a, b) else sum(log2(1 + abs(a - b)))
pack_noise <- 1e-12
pack_patch_zero <- 4096L
pack_key_columns <- c("year", "age", "cohort", "policy_year")

pack_default_opts <- list(rel_tol = 5e-5, hit_rate = 0.995, max_rel = 0.005, max_year = 2100L,
                          q_coef = 1e-5, q_scale = 5e-5, q_fine = 2^-18, order_coef = 3L, order_scale = 3L,
                          order_fine = 3L, series_floor = 5e-5, ulp_tolerance = 2, gzip_level = 9L, workers = 8L,
                          family_floor = 0, zero_floor = 0, strict = 0,
                          correct_px = 0, correct_cols = "^(deaths_avoided|cLYG)_")

# Accuracy for what the app shows rather than the CSVs' printed digits, in two layers. A coarse
# fit allows errors up to family_floor x the largest value of a series over all scenarios (the
# cheapest of 0.05%, 0.2%, 0.5% and 1% per table), which is fine for the large scenarios but not for small
# ones; then every scenario's series still off by more than strict = 0.1% of its own largest value
# (its chart height) gets its residual stored (patches). Scenarios with next to no effect (below
# 0.1% of the series' largest over all scenarios) are drawn as flat zero lines.
# Counts (deaths avoided, life-years gained: correct_cols) get corrections instead of patches: every
# value is brought to within half the last digit the tool shows for it (abbreviateHero(): whole
# numbers below 1000, then 3 significant figures as k / M) and within correct_px / 2 of its line's
# largest value; see pack_correct_step().
pack_display_opts <- function(opts = pack_default_opts) {
  utils::modifyList(opts, list(rel_tol = 5e-4, series_floor = 2e-3, family_floor = c(5e-4, 2e-3, 5e-3, 1e-2),
                               zero_floor = 1e-3, max_rel = 0.05, strict = 1e-3, correct_px = 0.0025))
}

# The same target as pack_default_opts in ~22% fewer bytes (taxes, 2025 inputs), used by
# run_tax_grid.R. Prevalence age-group series get one scale each (scale_by = "series"), so their
# curves are carried by the coefficients and the scale stream is nearly all zeros; cohort series,
# which the tool's check judges value by value, and counts (row_scale_counts: deaths and life-years
# are shown as whole numbers, so small values early in a long curve need their own scale) keep a
# scale per row. Coefficients are quantized 8x coarser (q_coef; tables that need it still fall back
# to finer steps), the job-scaled basis is tried first (job_first: at this step it is the one that
# fits at rank 3, and trying it first saves the plain basis's search above rank 3), and static
# values are stored to 2^-16 in log2 (1e-5 relative). Passes tcp-tool's test-coefficient-data.mjs
# and check-packed-display.mjs.
pack_compact_opts <- function(opts = pack_default_opts) {
  utils::modifyList(opts, list(scale_by = "series", row_scale_counts = TRUE, q_coef = 8e-5, job_first = TRUE,
                               q_fine = 2^-16))
}

# The display target (pack_display_opts()) in fewer bytes and less time, for the tax grid: as
# pack_compact_opts(), and cohort series share one scale too (scale_cohort_rows = FALSE: the
# display target judges lines and displayed digits, not each value), scales to 1% (q_scale, first
# differences), coefficients to 5e-4 of their series' largest (second differences), and one family
# floor (0.2%) instead of the cheapest of four (a quarter of the fits; the others were no smaller).
# Taxes, 2025 inputs: 2.2 MB against 4.7 MB with pack_default_opts(), and every displayed value and
# line within tcp-tool's check-packed-display.mjs limits.
pack_display_compact_opts <- function(opts = pack_default_opts) {
  utils::modifyList(pack_display_opts(pack_compact_opts(opts)),
                    list(scale_cohort_rows = FALSE, q_scale = 0.01, order_scale = 1L, q_coef = 5e-4,
                         order_coef = 2L, family_floor = 2e-3))
}

# Step of a count's correction (tcp-tool coefficientData.js correctStep() computes the same from
# the decoded fit): the last digit abbreviateHero() shows for the fitted value a (whole numbers
# below 1000; 1.23k, 45.6k, 789k, 1.23M, 12.3M), and no more than px x smax, the largest |fit| of the
# value's series in that scenario (its line), so the line moves by under px / 2 of its height.
pack_correct_step <- function(a, smax, px) {
  a <- abs(a)
  # abbreviateHero() picks its format from the value itself (99992 is "100.0k", steps of 100).
  u <- c(1, 10, 100, 1000, 1e4, 1e5)[findInterval(a, c(1000, 1e4, 1e5, 999500, 1e7)) + 1L]
  cap <- px * smax
  ifelse(cap > 0 & cap < u, cap, u)
}

pack_f32 <- function(x) {
  readBin(writeBin(as.numeric(x), raw(), size = 4, endian = "little"), "double", n = length(x), size = 4,
          endian = "little")
}

# Integers as zigzag LEB128 varints.
pack_varints <- function(x) {
  x <- as.numeric(x)
  n <- length(x)
  if (!n) return(raw(0))
  u <- ifelse(x >= 0, 2 * x, -2 * x - 1)
  nb <- rep(1, n)
  t <- u %/% 128
  while (any(t > 0)) {
    nb <- nb + (t > 0)
    t <- t %/% 128
  }
  start <- cumsum(nb) - nb
  out <- raw(sum(nb))
  for (k in seq_len(max(nb)) - 1) {
    i <- which(nb > k)
    out[start[i] + k + 1] <- as.raw((u[i] %/% 128^k) %% 128 + 128 * (nb[i] > k + 1))
  }
  out
}

# `order`-th differences within each run of equal `seg`, with zeros before each run's start (the
# reader undoes them with running sums per run).
pack_diff <- function(x, seg, order = 2) {
  x <- as.numeric(x)
  n <- length(x)
  if (!n) return(x)
  first <- c(TRUE, seg[-1] != seg[-n])
  for (o in seq_len(order)) {
    prev <- c(0, x[-n])
    prev[first] <- 0
    x <- x - prev
  }
  x
}

# For each value of A (a vector, or a matrix by column), the largest value of its column with the
# same seg: what apply(A, 2, function(x) ave(x, seg, FUN = max)) gives, from one radix sort over all
# columns instead of a split per column.
pack_seg_max <- function(A, seg) {
  A <- as.matrix(A)
  if (!length(A)) return(A)
  n <- length(seg)
  brk <- which(seg[-1] != seg[-n])
  if (length(brk) < n / 8) {
    # Few contiguous runs of seg (the usual series layout): maxima per run directly. A seg value in
    # more than one run takes the largest over its runs.
    start <- c(1L, brk + 1L)
    end <- c(brk, n)
    colmax <- if (requireNamespace("matrixStats", quietly = TRUE)) {
      function(ix) matrixStats::colMaxs(A, rows = ix)
    } else {
      function(ix) if (length(ix) == 1L) A[ix, ] else apply(A[ix, , drop = FALSE], 2, max)
    }
    m <- vapply(seq_along(start), function(r) colmax(start[r]:end[r]), numeric(ncol(A)))
    m <- matrix(m, ncol(A))
    run_seg <- seg[start]
    if (anyDuplicated(run_seg)) m <- t(apply(m, 1, function(x) ave(x, run_seg, FUN = max)))
    return(t(m)[rep(seq_along(start), end - start + 1L), , drop = FALSE])
  }
  g <- match(seg, unique(seg))
  key <- g + max(g) * (col(A) - 1L)
  o <- order(key, A, method = "radix")
  last <- o[!duplicated(key[o], fromLast = TRUE)]
  mx <- numeric(max(key))
  mx[key[last]] <- A[last]
  matrix(mx[key], nrow(A))
}

# Positions as runs: matrix of [start, length] where p increases by 1.
pack_runs <- function(p) {
  if (!length(p)) return(matrix(integer(0), 0, 2))
  br <- c(TRUE, diff(p) != 1)
  cbind(p[br], diff(c(which(br), length(p) + 1L)))
}

# Layout of one table's rows (key columns year, [age,] cohort, [policy_year]): rows up to max_year,
# grouped into series (policy year, cohort, and age unless age = year - cohort), sorted, with
# consecutive years in each. Returns the kept rows, their series order (canon: kept-row
# indices), each kept row's 0-based series-order position (pos), the series id of each
# series-order row (seg) and the series (cohort, first age, 1 if age = year - cohort else 0, first
# year, rows, policy year).
# Memoised: every state has the same rows per table and policy year, so the layout is computed
# once per process (looked up by identical() labels; a pure function of lab and max_year).
.pack_layout_memo <- new.env()
pack_layout <- function(lab, max_year) {
  n <- nrow(lab)
  for (m in .pack_layout_memo$items) {
    if (m$n == n && m$max_year == max_year && identical(m$lab, lab)) return(m$lay)
  }
  lay <- pack_layout_compute(lab, max_year)
  items <- .pack_layout_memo$items
  if (length(items) >= 64) items <- items[-1]
  .pack_layout_memo$items <- c(items, list(list(n = n, max_year = max_year, lab = lab, lay = lay)))
  lay
}
pack_layout_compute <- function(lab, max_year) {
  keep <- which(as.integer(lab$year) <= max_year)
  year <- as.integer(lab$year[keep])
  cohort <- as.character(lab$cohort[keep])
  py <- if (!is.null(lab$policy_year)) as.character(lab$policy_year[keep]) else rep(NA_character_, length(keep))
  has_age <- !is.null(lab$age)
  age <- if (has_age) as.character(lab$age[keep]) else rep(NA_character_, length(keep))
  linked <- rep(FALSE, length(keep))
  if (has_age) {
    num <- grepl("^[0-9]+$", cohort) & grepl("^[0-9]+$", age)
    linked[num] <- as.integer(age[num]) == year[num] - as.integer(cohort[num])
  }
  key <- paste(py, cohort, ifelse(linked, "", age), sep = "\r")
  # Series sorted (not in order of appearance) so areas with the same rows in another order share
  # one layout.
  keys <- sort(unique(key), method = "radix")
  sid <- match(key, keys)
  canon <- order(sid, year, method = "radix")
  pos <- integer(length(canon))
  pos[canon] <- seq_along(canon) - 1L
  first <- canon[!duplicated(sid[canon])]
  series <- data.frame(cohort = cohort[first], age = age[first], step = as.integer(linked[first]),
                       y0 = year[first], n = tabulate(sid, length(keys)), policy_year = py[first],
                       stringsAsFactors = FALSE)
  seg <- sid[canon]
  within <- seq_along(seg) - match(seg, seg)
  if (any(year[canon] != series$y0[seg] + within)) stop("table rows are not consecutive years within each series")
  list(keep = keep, canon = canon, pos = pos, seg = seg, series = series, has_age = has_age,
       has_policy_year = !is.null(lab$policy_year))
}

# Fits one table. X: [values x jobs], each fitted column's series-order rows stacked. Rows are
# normalized by s; when that needs more than 3 components (scenarios of very different size, e.g.
# effects 300x apart, lose precision to the largest), each job is also normalized by its own size,
# folded into its basis row, so small scenarios keep their relative precision. The fit with the
# lower rank is kept (fewer bytes).
# An error also counts as exact when it is within atol (per value of X, or 0: the CSV's printed
# precision, see pack_stored_atol()) or within series_floor x the largest value of its series (seg:
# series id per row) for that scenario: invisible on its chart, and 4 significant figures for any
# value above a tenth of the series' largest.
pack_fit <- function(X, opts, atol = 0, seg = NULL, correct = FALSE) {
  atol0 <- atol
  noise <- pack_noise * max(abs(X), 0)
  big <- abs(X) > noise
  # max_rel is checked on values large enough for it to mean something: atol / max_rel and 1% of
  # the series' largest (a value of 0.05 printed to 0.01 may decode as 0.06; every value counts in
  # hits).
  meaningful <- abs(X) > atol / opts$max_rel
  if (!is.null(seg) && length(X)) {
    smax <- pack_seg_max(abs(X), seg)
    meaningful <- meaningful & abs(X) > 0.01 * smax
    if (opts$series_floor > 0) atol <- pmax(atol, opts$series_floor * smax)
  }
  scale <- numeric(nrow(X))
  if (ncol(X)) {
    aX <- abs(X)
    scale <- aX[cbind(seq_len(nrow(X)), max.col(aX, ties.method = "first"))]
  }
  live <- scale > noise
  # Row scale: each row's own largest value, or (scale_by = "series") its series' largest, the
  # same for every row of the series, so the scale stream is nearly all zeros and the curve's shape
  # is carried by the coefficients.
  if (identical(opts$scale_by, "series") && !is.null(seg)) scale <- pack_seg_max(scale, if (is.null(opts$scale_seg)) seg else opts$scale_seg)[, 1]
  e <- round(log2(scale[live]) / opts$q_scale)
  s <- 2^(e * opts$q_scale)
  Dn <- X[live, , drop = FALSE] / s
  # Display target: errors up to family_floor x the series' largest value over all scenarios (its
  # family) are allowed, and a scenario's series whose decoded values all stay below zero_floor x
  # that largest value is decoded as exactly 0 (the reader does the same from the row scales), so
  # scenarios with next to no effect draw flat lines instead of fitting noise.
  zthr <- 0
  if (!is.null(seg) && length(X) && (opts$family_floor > 0 || opts$zero_floor > 0)) {
    S <- numeric(nrow(X))
    S[live] <- s
    fmax <- ave(S, seg, FUN = max)
    if (opts$family_floor > 0) {
      atol <- pmax(atol, opts$family_floor * fmax)
      meaningful <- meaningful & abs(X) > opts$family_floor * fmax / opts$max_rel
    }
    zthr <- opts$zero_floor * fmax
  }
  snap <- function(R) {
    if (!any(zthr > 0) || !any(R != 0)) return(R)
    rmax <- pack_seg_max(abs(R), seg)
    R[rmax < zthr] <- 0
    R
  }
  score <- function(R, snapped = TRUE) {
    if (snapped) R <- snap(R)
    if (pack_has_kernel()) {
      hz <- any(zthr > 0)
      return(.pack_kernel$pack_score_cpp(R, X, as.double(atol), big, meaningful, if (hz) as.double(zthr) else 0, hz, opts$rel_tol))
    }
    err <- abs(R - X)
    rel <- err / abs(X)
    # A snapped series decodes as 0; it was below zthr give or take the allowed error.
    tol <- if (any(zthr > 0)) atol + (R == 0 & X != 0) * zthr else atol
    rel[!big | err <= tol] <- 0
    c(hits = sum(rel <= opts$rel_tol), n = length(X), max_rel = max(0, rel[meaningful]))
  }
  good <- function(a) a[["hits"]] >= opts$hit_rate * a[["n"]] && a[["max_rel"]] <= opts$max_rel
  # Smallest rank meeting the target, for a basis and coefficient step q: ranks 1-4, then doubling,
  # then bisection (the accuracy grows with the rank).
  try_fit <- function(job_scale, max_rank, q) {
    R <- matrix(0, nrow(X), ncol(X))
    empty <- list(V = matrix(0, ncol(X), 0), C = matrix(0, sum(live), 0), a = score(R), ok = TRUE, q = q)
    if (!any(live) || good(empty$a)) return(empty)
    js <- if (job_scale) apply(abs(Dn), 2, max) else rep(1, ncol(X))
    js[!(js > 0)] <- 1
    basis <- svd(Dn / rep(js, each = nrow(Dn)) * row_weight, nu = 0, nv = min(dim(Dn)))$v
    # Signs made canonical (each vector sums to >= 0) so that areas' coefficients line up for the
    # cross-area prediction in pack_encode_table().
    sgn <- sign(colSums(basis))
    sgn[sgn == 0] <- 1
    basis <- basis * rep(sgn, each = nrow(basis)) * js
    tDn <- if (job_scale) t(Dn)  # once, not per rank tried
    at <- function(r) {
      V <- matrix(pack_f32(basis[, seq_len(r)]), ncol(X), r)
      # Projection onto the (orthonormal) basis; least squares when job-scaled (not orthogonal).
      C <- round((if (job_scale) t(qr.solve(V, tDn)) else Dn %*% V) / q)
      R[live, ] <- (C * q) %*% t(V) * s
      a <- score(R)
      list(V = V, C = C, a = a, ok = good(a), q = q)
    }
    top <- min(ncol(basis), max_rank)
    if (top < 1) return(c(at(1)[c("V", "C", "a", "q")], ok = FALSE))
    probes <- unique(pmin(top, c(1:4, 2^(3:12), 3 * 2^(1:11))))
    probes <- sort(probes[probes <= top])
    lo <- 0
    last <- NULL
    for (r in probes) {
      f <- at(r)
      if (f$ok) {
        while (r - lo > 1) {
          mid <- (lo + r) %/% 2
          g <- at(mid)
          if (g$ok) {
            r <- mid
            f <- g
          } else {
            lo <- mid
          }
        }
        return(f)
      }
      lo <- r
      last <- f
    }
    last
  }
  # Rows only a few printed units large are mostly rounding noise once normalized by s: they get
  # less say in the basis (they still only need to be right to within their printed unit).
  row_weight <- 1
  if (is.matrix(atol)) {
    u <- apply(atol[live, , drop = FALSE], 1, max)
    row_weight <- ifelse(u > 0, pmin(1, s / (1e3 * u)), 1)
  }
  better <- function(a, b) if (is.null(a) || (b$ok && !a$ok) || (b$ok == a$ok && b$a[["hits"]] > a$a[["hits"]])) b else a
  f <- NULL
  for (q in opts$q_coef * 10^-(0:3)) {
    if (isTRUE(opts$job_first)) {
      j <- try_fit(TRUE, 3, q)
      if (j$ok) {
        f <- j
        break
      }
    }
    # The plain basis up to rank 3 first. Past that the job-scaled basis is tried before the plain
    # one's search above rank 3 (several fits), which is only needed when the job-scaled one needs
    # more than 3 too; the result is the same as running both in full.
    u <- try_fit(FALSE, 3, q)
    if (u$ok) {
      f <- u
      break
    }
    j <- try_fit(TRUE, Inf, q)
    if (!(j$ok && ncol(j$V) <= 3)) {
      u <- try_fit(FALSE, Inf, q)
      if (u$ok) j <- try_fit(TRUE, ncol(u$V) - 1, q)
    }
    pick <- if (j$ok) j else u
    f <- better(f, pick)
    if (pick$ok) break
  }
  # Second layer: each scenario's series (a curve) still off by more than strict x its own largest
  # value (or its printed precision) after the fit gets its residual stored, in steps of a power of
  # two no larger than that, so every chart and its end value come out as the CSV's.
  patches <- NULL
  corr <- NULL
  Rfin <- NULL
  if (correct && !is.null(seg) && length(X)) {
    # Corrections (counts): per value, an integer k with fit + k * step within half a step of X,
    # step from the fit itself (pack_correct_step()), so the reader needs no scales.
    R <- matrix(0, nrow(X), ncol(X))
    if (ncol(f$V)) R[live, ] <- (f$C * f$q) %*% t(f$V) * s
    R <- snap(R)
    smax <- pack_seg_max(abs(R), seg)
    step <- pack_correct_step(R, smax, opts$correct_px)
    k1 <- round((X - R) / step)
    R1 <- R + k1 * step
    # Near a digit boundary the fit's step can be coarser than the true value's (fit 1000.3: 1.00k,
    # steps of 10; CSV 996: whole numbers). R1 is within step / 2 of X, so the step of the smallest
    # value X can be is no coarser than X's; where that is finer, a second integer follows.
    step2 <- pack_correct_step(pmax(0, abs(R1) - step / 2), smax, opts$correct_px)
    cand <- step2 < step
    k2 <- ifelse(cand, round((X - R1) / step2), 0)
    corr <- list(k1 = k1, k2 = k2, cand = cand)
    Rfin <- R1 + k2 * step2
    f$a <- score(Rfin, snapped = FALSE)
  } else if (opts$strict > 0 && !is.null(seg) && length(X)) {
    R <- matrix(0, nrow(X), ncol(X))
    if (ncol(f$V)) R[live, ] <- (f$C * f$q) %*% t(f$V) * s
    R <- snap(R)
    own <- pack_seg_max(abs(X), seg)
    tol <- pmax(atol0, opts$strict * own)
    ok <- abs(R - X) <= tol | (R == 0 & own < 2 * zthr)
    # Series (rows: sorted series ids, as segs) x scenarios with any value not ok.
    segs <- sort(unique(seg))
    notok <- pack_seg_max(matrix(as.numeric(!ok), nrow(X)), seg)[match(segs, seg), , drop = FALSE] > 0
    bad <- which(notok, arr.ind = TRUE)
    if (nrow(bad)) {
      bad <- bad[order(bad[, 1], bad[, 2]), , drop = FALSE]
      patches <- lapply(seq_len(nrow(bad)), function(i) {
        sg <- segs[bad[i, 1]]
        j <- bad[i, 2]
        ix <- which(seg == sg)
        # A series that is all 0 in the CSV is set to 0 (step pack_patch_zero, no values).
        if (!(own[ix[1], j] > 0)) return(list(seg = sg, job = j - 1L, e = pack_patch_zero, ints = numeric(0)))
        step_e <- floor(log2(max(opts$strict * own[ix[1], j], if (is.matrix(atol0)) max(atol0[ix, j]) else atol0, 1e-300)))
        ints <- round((X[ix, j] - R[ix, j]) / 2^step_e)
        list(seg = sg, job = j - 1L, e = step_e, ints = ints)
      })
      for (p in patches) {
        ix <- which(seg == p$seg)
        R[ix, p$job + 1L] <- if (p$e == pack_patch_zero) 0 else R[ix, p$job + 1L] + p$ints * 2^p$e
      }
    }
    Rfin <- R
    f$a <- score(R, snapped = FALSE)
  }
  if (is.null(Rfin)) {
    Rfin <- matrix(0, nrow(X), ncol(X))
    if (ncol(f$V)) Rfin[live, ] <- (f$C * f$q) %*% t(f$V) * s
    Rfin <- snap(Rfin)
  }
  # R: the values the reader decodes (pack_area() derives rows from them).
  list(live = live, e = e, C = f$C, V = f$V, rank = ncol(f$V), accuracy = f$a, q_coef = f$q, patches = patches, corr = corr,
       R = Rfin)
}

# With patches (strict > 0) the base fit can be coarser or finer: a looser family floor means a
# lower rank and more patched series. Fits once per family floor (opts$family_floor may list
# several) and keeps the one with the fewest encoded bytes (coefficients, basis and patches, before
# gzip).
pack_fit_cheapest <- function(X, opts, atol, seg, correct = FALSE) {
  if (length(opts$family_floor) < 2) return(pack_fit(X, opts, atol, seg, correct))
  best <- NULL
  for (ff in opts$family_floor) {
    f <- pack_fit(X, utils::modifyList(opts, list(family_floor = ff)), atol, seg, correct)
    sl <- seg[f$live]
    coef_bytes <- sum(vapply(seq_len(f$rank), function(k) length(pack_varints(pack_diff(f$C[, k], sl, opts$order_coef))), numeric(1)))
    patch_bytes <- sum(vapply(f$patches, function(p) length(pack_varints(c(1, p$job, p$e, pack_diff(p$ints, rep(0L, length(p$ints)), 2)))), numeric(1)))
    corr_bytes <- if (is.null(f$corr)) 0 else length(memCompress(pack_encode_corr(f$corr, seg), "gzip"))
    f$cost <- coef_bytes + 4 * ncol(X) * f$rank + patch_bytes + corr_bytes
    if (is.null(best) || f$cost < best$cost) best <- f
  }
  best
}

# How a table's value columns are stored, from its CSV value column names.
pack_spec <- function(value_cols) {
  pairs <- sub("_baseline$", "", grep("_baseline$", value_cols, value = TRUE))
  pairs <- pairs[sprintf("%s_policy", pairs) %in% value_cols]
  # sprintf, not paste0: paste0(character(0), "_x") is "_x".
  list(output = value_cols, pairs = pairs, baseline = sprintf("%s_baseline", pairs), diff = sprintf("%s_diff", pairs),
       other = setdiff(value_cols, sprintf(c("%s_baseline", "%s_policy", "%s_diff"), rep(pairs, each = 3))))
}

# The values a table stores, from one scenario's CSV values (matrix with the CSV's value columns).
# A diff within 1e-9 of its baseline is floating-point noise around a zero effect and is stored as 0.
pack_stored <- function(v, spec) {
  d <- vapply(spec$pairs, function(p) {
    dc <- sprintf("%s_diff", p)
    b <- v[, sprintf("%s_baseline", p)]
    x <- if (dc %in% colnames(v)) v[, dc] else b - v[, sprintf("%s_policy", p)]
    x[abs(x) <= 1e-9 * abs(b)] <- 0
    x
  }, numeric(nrow(v)))
  d <- matrix(d, nrow(v), length(spec$pairs), dimnames = list(NULL, spec$diff))
  cbind(d, v[, c(spec$baseline, spec$other), drop = FALSE])
}

# Unit in the last printed digit of each CSV value (character vector of one column). Writers drop
# trailing zeros (R writes round(108.80, 2) as 108.8), so the column's precision is inferred: the
# coarser of 10^-(its most decimals) and the unit of its most significant digits at the value's
# magnitude. Integer-only columns: 1. Unparsed values: 0 (must be exact).
pack_ulp <- function(x) {
  out <- numeric(length(x))
  ok <- !is.na(x) & grepl("^-?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?$", x)
  if (!any(ok)) return(out)
  m <- sub("[eE].*$", "", x[ok])
  ex <- ifelse(grepl("[eE]", x[ok]), suppressWarnings(as.numeric(sub("^.*[eE]", "", x[ok]))), 0)
  has_dec <- grepl(".", m, fixed = TRUE)
  if (!any(has_dec) && all(ex == 0)) {
    out[ok] <- 1
    return(out)
  }
  dec <- ifelse(has_dec, nchar(sub("^[^.]*[.]", "", m)), 0) - ex
  sig <- nchar(sub("^0+", "", gsub("[^0-9]", "", m)))
  v <- abs(as.numeric(x[ok]))
  mag <- ifelse(v > 0, floor(log10(v)), -Inf)
  out[ok] <- pmax(10^-max(dec), 10^(mag - max(sig) + 1))
  out
}

# The stored values' printed precision from one scenario's per-value ulp matrix (a diff from
# baseline - policy gets both units); pack_area() allows ulp_tolerance of these units (the CSV's
# own rounding is half a unit).
pack_stored_atol <- function(u, spec) {
  d <- vapply(spec$pairs, function(p) {
    dc <- sprintf("%s_diff", p)
    if (dc %in% colnames(u)) u[, dc] else u[, sprintf("%s_baseline", p)] + u[, sprintf("%s_policy", p)]
  }, numeric(nrow(u)))
  d <- matrix(d, nrow(u), length(spec$pairs), dimnames = list(NULL, spec$diff))
  cbind(d, u[, c(spec$baseline, spec$other), drop = FALSE])
}

# Union of rows (key columns without policy_year) over several labels/values sets; NULL when a row
# has different values in different sets.
pack_union <- function(labels_list, values_list) {
  lab <- do.call(rbind, labels_list)
  val <- do.call(rbind, values_list)
  key <- do.call(paste, c(lab, sep = "\r"))
  first <- !duplicated(key)
  u <- val[first, , drop = FALSE]
  d <- abs(val - u[match(key, key[first]), , drop = FALSE])
  if (any(d > 1e-9 * pmax(abs(val), 1e-300), na.rm = TRUE)) return(NULL)
  list(labels = lab[first, , drop = FALSE], values = u)
}

# Derived rows (format 5). Some rows follow from others, so the reader computes them instead of
# reading them (pack_area() checks each against the target on the values the reader decodes, and
# keeps the rows stored where it misses):
#   sum  a count's 18-99 age group = 18-24 + 25-44 + 45-64 + 65p (same years)
#   le   a birth cohort's life-years gained (cLYG_*) from its deaths avoided (deaths_avoided_*): the
#        model's YLL is SAD x NS.LE, never-smoker life expectancy at that age and year, so
#        cLYG(year) = sum over years so far of (deaths(year) - deaths(year - 1)) x LE(cohort, year).
#        LE is read off the data (the same in every scenario: the step in life-years over the step
#        in deaths, from the scenario with the largest step) and stored once per area with the
#        static values (columns "le:<column>").
pack_sum_parts <- list(`18-99` = c("18-24", "25-44", "45-64", "65p"))

# The life-years table and the deaths table it derives from, with the column pairs; NULL if absent.
pack_le_pair <- function(tabs) {
  cols <- lapply(tabs, function(t) colnames(t$values[[1]]))
  to <- names(cols)[vapply(cols, function(c) length(c) > 0 && all(grepl("^cLYG_", c)), logical(1))]
  from <- names(cols)[vapply(cols, function(c) length(c) > 0 && all(grepl("^deaths_avoided_", c)), logical(1))]
  if (length(to) != 1 || length(from) != 1) return(NULL)
  if (!setequal(sub("^cLYG_", "", cols[[to]]), sub("^deaths_avoided_", "", cols[[from]]))) return(NULL)
  list(from = from, to = to, columns = setNames(sub("^cLYG_", "deaths_avoided_", cols[[to]]), cols[[to]]))
}

# LE per birth-cohort row and life-years column, over every group of one area, quantized as the
# static values are stored: list(labels (year, [age,] cohort), values (matrix, columns "le:<col>"),
# key ("cohort|year")). NULL when there are no cohort rows.
pack_le_static <- function(tables, pair, opts) {
  parts <- list()
  has_age <- FALSE
  for (g in names(tables)) {
    L <- tables[[g]][[pair$to]]
    D <- tables[[g]][[pair$from]]
    has_age <- !is.null(L$labels$age)
    py <- if (is.null(L$labels$policy_year)) "" else L$labels$policy_year
    pyd <- if (is.null(D$labels$policy_year)) "" else D$labels$policy_year
    yr <- as.integer(L$labels$year)
    coh <- suppressWarnings(as.integer(L$labels$cohort))
    kd <- paste(D$labels$cohort, D$labels$year, pyd)
    m <- match(paste(L$labels$cohort, yr, py), kd)
    rows <- which(!is.na(coh) & !is.na(m) & yr <= opts$max_year)
    if (!length(rows)) next
    pl <- match(paste(L$labels$cohort, yr - 1L, py), paste(L$labels$cohort, yr, py))[rows]
    pd <- match(paste(L$labels$cohort, yr - 1L, py), kd)[rows]
    for (col in names(pair$columns)) {
      dcol <- pair$columns[[col]]
      step <- function(v, r, prev, cc) v[r, cc] - ifelse(is.na(prev), 0, v[pmax(1L, prev), cc])
      dd <- matrix(vapply(D$values, function(v) step(v, m[rows], pd, dcol), numeric(length(rows))), length(rows))
      dl <- matrix(vapply(L$values, function(v) step(v, rows, pl, col), numeric(length(rows))), length(rows))
      dd[is.na(dd)] <- 0
      dl[is.na(dl)] <- 0
      j <- max.col(abs(dd), ties.method = "first")
      ij <- cbind(seq_along(rows), j)
      a <- abs(dd[ij])
      parts[[length(parts) + 1]] <- list(cohort = L$labels$cohort[rows], year = yr[rows], col = rep(col, length(rows)), a = a,
                                         r = ifelse(a > 0, dl[ij] / dd[ij], 0))
    }
  }
  if (!length(parts)) return(NULL)
  # Bound once (rbind() of data frames in the loop was most of this function's time).
  acc <- data.frame(lapply(setNames(nm = names(parts[[1]])), function(k) unlist(lapply(parts, `[[`, k), use.names = FALSE)),
                    stringsAsFactors = FALSE)
  acc <- acc[order(-acc$a), , drop = FALSE]
  acc <- acc[!duplicated(acc[c("cohort", "year", "col")]), , drop = FALSE]
  keys <- unique(acc[c("cohort", "year")])
  keys <- keys[order(keys$cohort, keys$year), , drop = FALSE]
  key <- paste(keys$cohort, keys$year, sep = "|")
  vals <- vapply(names(pair$columns), function(col) {
    s <- acc[acc$col == col, , drop = FALSE]
    s$r[match(key, paste(s$cohort, s$year, sep = "|"))]
  }, numeric(nrow(keys)))
  vals <- matrix(vals, nrow(keys))
  vals[is.na(vals)] <- 0
  q <- opts$q_fine
  vals <- ifelse(vals == 0, 0, sign(vals) * 2^(round(log2(abs(vals)) / q) * q))
  colnames(vals) <- paste0("le:", names(pair$columns))
  labels <- data.frame(year = as.character(keys$year), stringsAsFactors = FALSE)
  if (has_age) labels$age <- as.character(keys$year - as.integer(keys$cohort))
  labels$cohort <- keys$cohort
  list(labels = labels, values = vals, key = key)
}

# A layout without some series (1-based ids of lay$series): the rows that are fitted.
pack_sublayout <- function(lay, drop) {
  if (!length(drop)) return(lay)
  keep_s <- setdiff(seq_len(nrow(lay$series)), drop)
  rows <- !(lay$seg %in% drop)
  list(canon = lay$canon[rows], seg = match(lay$seg[rows], keep_s), series = lay$series[keep_s, , drop = FALSE],
       rows = rows)
}

# Rows the reader could derive in one table of one group: list of list(s, rule = "sum", parts) or
# list(s, rule = "le", from) (series ids, 1-based; from: the deaths table's series).
pack_derive_candidates <- function(t, tab, lay, fitted, opts, pair, le, gfits) {
  if (isFALSE(opts$derive) || !length(fitted)) return(list())
  sr <- lay$series
  out <- list()
  rows_of <- function(id) lay$keep[lay$canon[lay$seg == id]]
  if (all(grepl(opts$correct_cols, fitted))) {
    for (whole in names(pack_sum_parts)) for (s in which(sr$cohort == "ALL" & sr$age %in% whole)) {
      parts <- vapply(pack_sum_parts[[whole]], function(a) {
        k <- which(sr$cohort == "ALL" & sr$age %in% a & sr$y0 == sr$y0[s] & sr$n == sr$n[s] &
                     sr$policy_year %in% sr$policy_year[s])
        if (length(k) == 1) k else NA_integer_
      }, integer(1))
      if (anyNA(parts)) next
      # Only where the input is the sum (every scenario and column), up to the inputs' rounding (6
      # significant figures each); the derived values are then checked against the target.
      exact <- all(vapply(tab$values, function(v) {
        w <- v[rows_of(s), fitted, drop = FALSE]
        u <- Reduce(`+`, lapply(parts, function(p) v[rows_of(p), fitted, drop = FALSE]))
        all(abs(w - u) <= 1e-5 * max(abs(w), 1e-12), na.rm = TRUE)
      }, logical(1)))
      if (exact) out[[length(out) + 1]] <- list(s = s, rule = "sum", parts = unname(parts))
    }
  }
  if (!is.null(pair) && t == pair$to && !is.null(le) && !is.null(gfits[[pair$from]])) {
    ds <- gfits[[pair$from]]$layout$series
    for (s in which(grepl("^[0-9]+$", sr$cohort))) {
      k <- which(ds$cohort == sr$cohort[s] & ds$y0 == sr$y0[s] & ds$n == sr$n[s] & ds$step == sr$step[s] &
                   ds$policy_year %in% sr$policy_year[s] & (is.na(ds$age) | ds$age %in% sr$age[s]))
      if (length(k) != 1) next
      if (anyNA(match(paste(sr$cohort[s], sr$y0[s] + seq_len(sr$n[s]) - 1L, sep = "|"), le$key))) next
      out[[length(out) + 1]] <- list(s = s, rule = "le", from = k)
    }
  }
  out
}

# Fraction of values within target, as pack_fit() scores (target, series and family floors), for
# derived values R against the input X (both: rows x jobs; seg: series per row).
pack_score <- function(R, X, atol, seg, opts) {
  if (!length(X)) return(c(hits = 0, n = 0, max_rel = 0))
  big <- abs(X) > pack_noise * max(abs(X), 0)
  smax <- pack_seg_max(abs(X), seg)
  meaningful <- abs(X) > atol / opts$max_rel & abs(X) > 0.01 * smax
  tol <- pmax(atol, opts$series_floor * smax)
  if (any(opts$family_floor > 0)) {
    fmax <- matrix(apply(smax, 1, max), nrow(X), ncol(X))
    tol <- pmax(tol, max(opts$family_floor) * fmax)
    meaningful <- meaningful & abs(X) > max(opts$family_floor) * fmax / opts$max_rel
  }
  err <- abs(R - X)
  rel <- err / abs(X)
  rel[!big | err <= tol] <- 0
  c(hits = sum(rel <= opts$rel_tol), n = length(X), max_rel = max(0, rel[meaningful]))
}

# Fits one table of one group with some series derived (der, see pack_derive_candidates()), and
# checks the derived rows on the decoded values. Returns list(ok, fit); fit$full holds the decoded
# values of every row (columns stacked, series order) for later tables' derivations.
pack_fit_table <- function(tab, lay, fitted, spec, opts, der, gfits, le, pair, t) {
  drop <- vapply(der, `[[`, 0L, "s")
  sub <- pack_sublayout(lay, drop)
  nf <- length(sub$canon)
  N <- length(lay$canon)
  stored <- lapply(tab$values, function(v) pack_stored(v, spec)[lay$keep[lay$canon], fitted, drop = FALSE])
  ulp <- if (!is.null(tab$ulp)) lapply(tab$ulp, function(u) pack_stored_atol(u, spec)[lay$keep[lay$canon], fitted, drop = FALSE])
  sub_rows <- if (is.null(sub$rows)) rep(TRUE, N) else sub$rows
  X <- vapply(stored, function(v) as.vector(v[sub_rows, , drop = FALSE]), numeric(nf * length(fitted)))
  if (!is.matrix(X)) X <- matrix(X, ncol = length(tab$values))
  X[is.na(X)] <- 0
  atol <- 0
  if (!is.null(ulp)) {
    atol <- vapply(ulp, function(u) as.vector(u[sub_rows, , drop = FALSE]), numeric(nf * length(fitted)))
    atol <- opts$ulp_tolerance * matrix(atol, ncol = length(tab$ulp))
  }
  seg <- rep(seq_along(fitted) - 1L, each = nf) * nrow(sub$series) + sub$seg
  correct <- opts$correct_px > 0 && length(fitted) && all(grepl(opts$correct_cols, fitted))
  fopts <- opts
  # Counts (deaths avoided, life-years gained) are shown as whole numbers below 1000: without
  # corrections (correct_px) their rows keep their own scale, so small values early in a long
  # curve stay right to the displayed digit.
  if (identical(opts$scale_by, "series") && isTRUE(opts$row_scale_counts) && !correct &&
      length(fitted) && all(grepl(opts$correct_cols, fitted))) {
    fopts$scale_by <- "row"
  }
  if (identical(fopts$scale_by, "series") && !isFALSE(opts$scale_cohort_rows)) {
    # Cohort series (age = year - cohort) are judged value by value, so their rows keep their
    # own scale; age-group series share one.
    linked <- rep(sub$series$step[sub$seg] == 1, length(fitted))
    fopts$scale_seg <- ifelse(linked, -seq_along(seg), seg)
  }
  fit <- pack_fit_cheapest(X, fopts, atol, seg, correct)
  # Every row as the reader decodes it: the fitted rows, then the derived ones.
  full <- matrix(0, N * length(fitted), ncol(X))
  for (c in seq_along(fitted)) full[(c - 1) * N + which(sub_rows), ] <- fit$R[(c - 1) * nf + seq_len(nf), , drop = FALSE]
  acc <- fit$accuracy
  ok <- TRUE
  if (length(der)) {
    Xd <- NULL
    Rd <- NULL
    Ad <- NULL
    segd <- NULL
    for (d in der) {
      ix <- which(lay$seg == d$s)
      for (c in seq_along(fitted)) {
        if (d$rule == "sum") {
          v <- Reduce(`+`, lapply(d$parts, function(p) full[(c - 1) * N + which(lay$seg == p), , drop = FALSE]))
        } else {
          g <- gfits[[pair$from]]
          dc <- match(pair$columns[[fitted[c]]], g$fitted)
          Nd <- length(g$layout$canon)
          D <- g$full[(dc - 1) * Nd + which(g$layout$seg == d$from), , drop = FALSE]
          leq <- le$values[match(paste(lay$series$cohort[d$s], lay$series$y0[d$s] + seq_along(ix) - 1L, sep = "|"), le$key),
                           paste0("le:", fitted[c])]
          v <- apply(rbind(D[1, , drop = FALSE], diff(D)) * leq, 2, cumsum)
          v <- matrix(v, length(ix))
        }
        full[(c - 1) * N + ix, ] <- v
        Rd <- rbind(Rd, v)
        Xd <- rbind(Xd, do.call(cbind, lapply(stored, function(m) m[ix, c])))
        Ad <- rbind(Ad, if (is.null(ulp)) matrix(0, length(ix), ncol(X)) else opts$ulp_tolerance * do.call(cbind, lapply(ulp, function(m) m[ix, c])))
        segd <- c(segd, rep(length(segd) + 1L, length(ix)))
      }
    }
    Xd[is.na(Xd)] <- 0
    a <- pack_score(Rd, Xd, Ad, segd, opts)
    ok <- a[["hits"]] >= opts$hit_rate * a[["n"]] && a[["max_rel"]] <= opts$max_rel
    acc <- c(hits = acc[["hits"]] + a[["hits"]], n = acc[["n"]] + a[["n"]], max_rel = max(acc[["max_rel"]], a[["max_rel"]]))
  }
  e <- rep(NA_real_, nrow(X))
  e[fit$live] <- fit$e
  C <- matrix(NA_real_, nrow(X), fit$rank)
  C[fit$live, ] <- fit$C
  list(ok = ok, fit = list(rank = fit$rank, jobs = ncol(X), accuracy = acc, layout = lay, fit_layout = sub, derived = der,
                           q_coef = fit$q_coef, fitted = fitted, spec = spec, seg = seg, live = fit$live, e = e, C = C,
                           V = fit$V, patches = fit$patches, corr = fit$corr, full = full))
}

# One area, fitted. tables[[group]][[table]] = list(labels = the CSV key columns (character),
# values = one matrix per distinct scenario (job) with the CSV's value columns, ulp = optional, the
# same shape, each value's last printed digit, see pack_ulp()), tags[[table]],
# tag_job[[table]] (0-based job per tag). Returns, per group and table, the fit with its layout,
# and per table the static values on the union of its rows (for life-years: LE, when derived).
pack_area <- function(tables, tags, tag_job, opts) {
  groups <- names(tables)
  table_names <- names(tables[[1]])
  pair <- if (!isFALSE(opts$derive)) pack_le_pair(tables[[1]]) else NULL
  le <- if (!is.null(pair)) pack_le_static(tables, pair, opts) else NULL
  # The deaths table is fitted before the life-years table derived from it.
  if (!is.null(pair)) table_names <- c(setdiff(table_names, pair$to), pair$to)
  out <- list(groups = list(), static = list(), tags = tags, tag_job = tag_job)
  for (t in table_names) {
    spec <- pack_spec(colnames(tables[[1]][[t]]$values[[1]]))
    lays <- lapply(groups, function(g) pack_layout(tables[[g]][[t]]$labels, opts$max_year))
    names(lays) <- groups
    # Static baselines: the same for every job, and in every group / policy year with the row.
    static <- character(0)
    union <- NULL
    if (length(spec$baseline)) {
      same <- vapply(spec$baseline, function(b) all(vapply(groups, function(g) {
        v <- sapply(tables[[g]][[t]]$values, function(m) m[lays[[g]]$keep, b])
        v <- matrix(v, ncol = length(tables[[g]][[t]]$values))
        all(abs(v - v[, 1]) <= 1e-9 * pmax(abs(v[, 1]), 1e-300), na.rm = TRUE)
      }, logical(1))), logical(1))
      cand <- spec$baseline[same]
      if (length(cand)) {
        kc <- intersect(c("year", "age", "cohort"), names(tables[[1]][[t]]$labels))
        union <- pack_union(lapply(groups, function(g) tables[[g]][[t]]$labels[lays[[g]]$keep, kc, drop = FALSE]),
                            lapply(groups, function(g) tables[[g]][[t]]$values[[1]][lays[[g]]$keep, cand, drop = FALSE]))
        if (!is.null(union)) static <- cand
      }
    }
    fitted <- c(spec$diff, setdiff(spec$baseline, static), spec$other)
    uses_le <- FALSE
    for (g in groups) {
      cands <- pack_derive_candidates(t, tables[[g]][[t]], lays[[g]], fitted, opts, pair, le, out$groups[[g]])
      # All derivations, else only the sums, else none (rows stored as before).
      tries <- unique(list(cands, Filter(function(d) d$rule == "sum", cands), list()))
      for (der in tries) {
        res <- pack_fit_table(tables[[g]][[t]], lays[[g]], fitted, spec, opts, der, out$groups[[g]], le, pair, t)
        if (res$ok) break
      }
      out$groups[[g]][[t]] <- res$fit
      uses_le <- uses_le || any(vapply(res$fit$derived, function(d) d$rule == "le", logical(1)))
    }
    out$static[[t]] <- list(columns = static, labels = if (length(static)) union$labels,
                            values = if (length(static)) union$values[, static, drop = FALSE])
    if (uses_le && !length(static)) {
      out$static[[t]] <- list(columns = colnames(le$values), labels = le$labels, values = le$values)
    }
  }
  # Decoded values are only needed while fitting.
  for (g in groups) for (t in table_names) out$groups[[g]][[t]]$full <- NULL
  out$groups <- lapply(out$groups, function(x) x[names(tables[[1]])])
  out
}

# Derived rows for the header: [{s, sum: [...]}, {s, le: from}] (0-based series ids).
pack_derived_json <- function(der) {
  I(lapply(der, function(d) if (d$rule == "sum") list(s = d$s - 1L, sum = I(d$parts - 1L)) else list(s = d$s - 1L, le = d$from - 1L)))
}

# Corrections (pack_fit()'s corr, matrices values x jobs) as varints: per job the first integers as
# first differences along each series; then per job the number of values with a second integer and
# those integers, in value order.
pack_encode_corr <- function(corr, seg) {
  first <- lapply(seq_len(ncol(corr$k1)), function(j) pack_varints(pack_diff(corr$k1[, j], seg, 1)))
  second <- lapply(seq_len(ncol(corr$k1)), function(j) pack_varints(c(sum(corr$cand[, j]), corr$k2[corr$cand[, j], j])))
  unlist(c(first, second), use.names = FALSE)
}

# Encodes one table of one group for all areas, in file order. Each component (e, then c_1 ..
# c_rank) is stored as its own differences, or as the differences of its residual against an
# earlier area's same component (same fitted columns, where that area's value changes too),
# whichever looks smaller; refs gives the choice per component (0-based area index, or -1).
pack_encode_table <- function(fits, opts) {
  comp <- function(g, k) if (k == 1) g$e else g$C[, k - 1]
  ord_of <- function(k) if (k == 1) opts$order_scale else opts$order_coef
  # Each area's components differenced on its own live rows, computed once. pack_diff() is linear
  # and the components are integers, so diff(x - y) = diff(x) - diff(y) exactly: an area whose live
  # rows and series match the referenced one's reuses its differences.
  own <- lapply(fits, function(f) {
    sl <- f$seg[f$live]
    lapply(seq_len(1 + f$rank), function(k) pack_diff(comp(f, k)[f$live], sl, ord_of(k)))
  })
  lapply(seq_along(fits), function(i) {
    f <- fits[[i]]
    live <- f$live
    sl <- f$seg[live]
    streams <- list()
    refs <- integer(0)
    for (k in seq_len(1 + f$rank)) {
      ord <- ord_of(k)
      x <- comp(f, k)
      best <- own[[i]][[k]]
      best_cost <- pack_cost(best)
      ref <- -1L
      for (m in seq_len(i - 1)) {
        g <- fits[[m]]
        if (k > 1 + g$rank || !identical(g$fitted, f$fitted) || length(g$live) != length(live)) next
        same <- identical(g$live, live) && identical(g$seg, f$seg)
        d <- if (!same) {
          y <- comp(g, k)
          pack_diff((x - ifelse(is.na(y), 0, y))[live], sl, ord)
        }
        cd <- if (same) pack_cost_diff(own[[i]][[k]], own[[m]][[k]]) else pack_cost(d)
        if (cd < best_cost) {
          best <- if (same) own[[i]][[k]] - own[[m]][[k]] else d
          best_cost <- cd
          ref <- m - 1L
        }
      }
      streams[[k]] <- pack_varints(best)
      refs[k] <- ref
    }
    # Patches: count, then per patch (by series, then scenario) the series id step from the last,
    # the 0-based scenario, the step's power of two, and the residuals as 2nd differences.
    pv <- c(length(f$patches), unlist(lapply(seq_along(f$patches), function(i) {
      p <- f$patches[[i]]
      # seg is 1-based within each column (pack_layout); the reader counts series from 0.
      prev <- if (i > 1) f$patches[[i - 1]]$seg else 1
      c(p$seg - prev, p$job, p$e, pack_diff(p$ints, rep(0L, length(p$ints)), 2))
    })))
    list(mask = pack_varints(pack_diff(live, f$seg, 1)), scale = streams[[1]], patch = pack_varints(pv),
         corr = if (!is.null(f$corr)) pack_encode_corr(f$corr, f$seg),
         coef = unlist(streams[-1], use.names = FALSE), refs = refs,
         basis = writeBin(as.vector(t(f$V)), raw(), size = 4, endian = "little"))
  })
}

# Signed values (NA as 0): a sign mask and log2|x| / q.
pack_signed <- function(x, seg, q, order) {
  s <- sign(x)
  s[is.na(s)] <- 0
  ok <- s != 0
  list(sign = pack_varints(pack_diff(s, seg, 1)), log = pack_varints(pack_diff(round(log2(abs(x[ok])) / q), seg[ok], order)))
}

pack_json <- function(x) {
  charToRaw(enc2utf8(as.character(jsonlite::toJSON(x, auto_unbox = TRUE, digits = NA, na = "null", null = "null"))))
}

pack_write_file <- function(path, header, sections, opts) {
  off <- 0
  header$sections <- list()
  sections <- lapply(sections, function(x) if (is.null(x)) raw(0) else x)
  for (nm in names(sections)) {
    header$sections[[nm]] <- I(c(off, length(sections[[nm]])))
    off <- off + length(sections[[nm]])
  }
  json <- pack_json(header)
  tmp <- paste0(path, ".tmp")
  con <- gzfile(tmp, "wb", compression = opts$gzip_level)
  writeBin(charToRaw("TCPP"), con)
  writeBin(length(json), con, size = 4, endian = "little")
  writeBin(json, con)
  for (s in sections) writeBin(s, con)
  close(con)
  file.rename(tmp, path)
  file.size(path)
}

pack_series_json <- function(series) {
  na_null <- function(x) if (is.na(x)) NULL else x
  lapply(seq_len(nrow(series)), function(i) {
    list(series$cohort[i], na_null(series$age[i]), series$step[i], series$y0[i], series$n[i], na_null(series$policy_year[i]))
  })
}

# Writes the packed files.
#   areas:    per area (named), pack_area()'s result. All areas must have the same groups, tables
#             and rows (row order may differ).
#   prefixes: per table, the CSV file name prefix (e.g. results, sp).
#   us:       list(mode = "stored" (US is one of the areas), "derived" (taxes: the browser builds it
#             from the states, needs weights) or "none"; weights: per state list(male, female) on
#             the results static rows; order: per group, the US results rows as indices into the
#             group's kept results rows).
#   groups_in_path: whether the CSV paths have a {group} folder.
# Returns the manifest's stats.
pack_write <- function(dir, areas, prefixes, us, groups_in_path, opts, source = "tcp-model-code R-fast", group_column = NULL) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  # Files from before the .gz names (.gz.zip) would otherwise be left next to the new ones.
  unlink(list.files(dir, "\\.gz\\.zip$", recursive = TRUE, full.names = TRUE))
  # Areas in order of mean baseline (the first static or fitted baseline), so neighbours are
  # similar for the cross-area prediction.
  level <- vapply(areas, function(a) {
    s <- Filter(function(x) any(grepl("_baseline$", x$columns)), a$static)
    if (length(s)) mean(abs(s[[1]]$values[, grep("_baseline$", s[[1]]$columns)[1]]), na.rm = TRUE) else 0
  }, numeric(1))
  names_in <- names(areas)
  states <- names_in[order(level, names_in, method = "radix")]
  ref <- areas[[1]]
  groups <- names(ref$groups)
  table_names <- names(ref$groups[[1]])
  for (st in states) for (g in groups) for (t in table_names) {
    a <- areas[[st]]$groups[[g]][[t]]$layout
    b <- ref$groups[[g]][[t]]$layout
    if (!identical(a$series, b$series)) stop("table ", t, " rows of ", st, " differ from ", names_in[1])
  }
  all_tags <- lapply(setNames(nm = table_names), function(t) sort(unique(unlist(lapply(areas, function(a) a$tags[[t]]))), method = "radix"))

  # One group's file (every area), returns its size.
  write_group_file <- function(g, file_areas, path) {
    # Header values shared by tables or areas are written once: tags (when every table has the
    # same), and per area tagJob and jobs (when the same for every table); fitted per table (the
    # first area's) with per-area overrides.
    same_tags <- length(unique(all_tags)) == 1
    tables <- lapply(setNames(nm = table_names), function(t) {
      f <- ref$groups[[g]][[t]]
      lay <- f$layout
      o <- us$order[[g]][[t]]
      keys <- c("year", if (lay$has_age) "age", "cohort", if (lay$has_policy_year) "policy_year")
      # Derived rows (format 5): the first area's, with per-area overrides; life-years derived from
      # deaths name the deaths table and the column pairs (LE: common file, columns "le:<column>").
      pair <- if (any(vapply(areas, function(a) any(vapply(a$groups[[g]][[t]]$derived, function(d) d$rule == "le", logical(1))), logical(1)))) {
        cols <- f$fitted
        list(table = names(ref$groups[[g]])[vapply(ref$groups[[g]], function(x) all(grepl("^deaths_avoided_", x$fitted)) && length(x$fitted) > 0, logical(1))][1],
             columns = as.list(setNames(sub("^cLYG_", "deaths_avoided_", cols), cols)))
      }
      list(prefix = prefixes[[t]], keys = I(keys), output = I(f$spec$output), pairs = I(f$spec$pairs),
           fitted = I(f$fitted), tags = if (!same_tags) I(all_tags[[t]]), rows = length(lay$canon),
           series = pack_series_json(lay$series), order = pack_runs(lay$pos),
           derived = if (length(f$derived)) pack_derived_json(f$derived), leFrom = pair,
           correct = if (!is.null(f$corr)) opts$correct_px,
           usOrder = if (!is.null(o)) pack_runs(lay$pos[o]))
    })
    enc <- lapply(setNames(nm = table_names), function(t) {
      setNames(pack_encode_table(lapply(file_areas, function(st) areas[[st]]$groups[[g]][[t]]), opts), file_areas)
    })
    area_hdr <- lapply(file_areas, function(st) {
      a <- areas[[st]]
      tjs <- lapply(setNames(nm = table_names), function(t) {
        tj <- rep(-1L, length(all_tags[[t]]))
        tj[match(a$tags[[t]], all_tags[[t]])] <- a$tag_job[[t]]
        tj
      })
      jobs <- vapply(table_names, function(t) a$groups[[g]][[t]]$jobs, numeric(1))
      shared <- length(unique(tjs)) == 1 && length(unique(jobs)) == 1
      list(area = st, jobs = if (shared) jobs[[1]], tagJob = if (shared) I(tjs[[1]]),
           tables = lapply(setNames(nm = table_names), function(t) {
             f <- a$groups[[g]][[t]]
             own <- f$layout$pos
             list(jobs = if (!shared) f$jobs, tagJob = if (!shared) I(tjs[[t]]),
                  fitted = if (!identical(f$fitted, ref$groups[[g]][[t]]$fitted)) I(f$fitted),
                  derived = if (!identical(f$derived, ref$groups[[g]][[t]]$derived)) pack_derived_json(f$derived),
                  rank = f$rank, ref = I(enc[[t]][[st]]$refs), qCoef = if (f$q_coef != opts$q_coef) f$q_coef,
                  corrBytes = if (!is.null(f$corr)) length(enc[[t]][[st]]$corr),
                  order = if (!identical(own, ref$groups[[g]][[t]]$layout$pos)) pack_runs(own))
           }))
    })
    sec <- function(name) unlist(lapply(file_areas, function(st) lapply(table_names, function(t) enc[[t]][[st]][[name]])), use.names = FALSE)
    header <- list(format = "tcp-policy-packed", formatVersion = 5L, file = "group", group = g, maxYear = opts$max_year,
                   quant = c(list(coef = opts$q_coef, scale = opts$q_scale, orderCoef = opts$order_coef, orderScale = opts$order_scale),
                             if (opts$zero_floor > 0) list(zero = opts$zero_floor)),
                   tags = if (same_tags) I(all_tags[[1]]), tables = tables, areas = area_hdr)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    sections <- list(mask = sec("mask"), scale = sec("scale"), coef = sec("coef"), basis = sec("basis"))
    if (opts$strict > 0) sections$patch <- sec("patch")
    if (opts$correct_px > 0) sections$corr <- sec("corr")
    pack_write_file(path, header, sections, opts)
  }
  # Common file: static values per area and table, and the US weights. Returns its size.
  write_common_file <- function() {
    static_tables <- lapply(setNames(nm = table_names), function(t) {
      s <- Filter(function(a) length(a$static[[t]]$columns), areas)
      if (!length(s)) return(NULL)
      lay <- pack_layout(s[[1]]$static[[t]]$labels, opts$max_year)
      list(layout = lay, json = list(series = pack_series_json(lay$series)))
    })
    sseg <- function(lay, k) rep(seq_len(k) - 1L, each = length(lay$canon)) * nrow(lay$series) + lay$seg
    st_enc <- lapply(states, function(st) lapply(table_names, function(t) {
      s <- areas[[st]]$static[[t]]
      if (!length(s$columns)) return(NULL)
      # The area's rows may be in another order: encode through its own layout, which must match.
      lay <- pack_layout(s$labels, opts$max_year)
      if (!identical(lay$series, static_tables[[t]]$layout$series)) stop("static rows of ", st, " ", t, " differ")
      pack_signed(as.vector(s$values[lay$canon, , drop = FALSE]), sseg(lay, length(s$columns)), opts$q_fine, opts$order_fine)
    }))
    cat_sec <- function(l, name) unlist(lapply(l, function(x) lapply(x, `[[`, name)), use.names = FALSE)
    sections <- list(staticSign = cat_sec(st_enc, "sign"), staticLog = cat_sec(st_enc, "log"))
    weights_hdr <- NULL
    if (identical(us$mode, "derived")) {
      lay <- static_tables$results$layout
      w_enc <- lapply(setdiff(states, "US"), function(st) {
        list(pack_signed(as.vector(cbind(us$weights[[st]]$male, us$weights[[st]]$female)[lay$canon, , drop = FALSE]),
                         sseg(lay, 2), opts$q_fine, opts$order_fine))
      })
      sections$weightSign <- cat_sec(w_enc, "sign")
      sections$weightLog <- cat_sec(w_enc, "log")
      weights_hdr <- list(table = "results", sexes = I(c("male", "female")), areas = I(setdiff(states, "US")))
    }
    header <- list(format = "tcp-policy-packed", formatVersion = 5L, file = "common", maxYear = opts$max_year,
                   quant = list(fine = opts$q_fine, orderFine = opts$order_fine),
                   tables = lapply(Filter(Negate(is.null), static_tables), `[[`, "json"),
                   areas = lapply(states, function(st) list(area = st, static = lapply(setNames(nm = table_names), function(t) I(areas[[st]]$static[[t]]$columns)))),
                   weights = weights_hdr)
    pack_write_file(file.path(dir, "common.gz"), header, sections, opts)
  }
  # One task per group (its tables encoded, then its file written) and one for the common file,
  # all in parallel: one round of forks, and the common file overlaps the groups.
  tasks <- c(groups, "")
  cores <- if (.Platform$OS.type == "unix") max(1L, min(opts$workers, length(tasks))) else 1L
  done <- parallel::mclapply(tasks, function(g) tryCatch({
    if (nzchar(g)) write_group_file(g, states, file.path(dir, paste0(g, ".gz"))) else write_common_file()
  }, error = function(e) e), mc.cores = cores, mc.preschedule = FALSE)
  for (d in done) if (inherits(d, "error") || inherits(d, "try-error")) stop("writing a file failed: ", conditionMessage(d))
  bytes <- setNames(as.list(unlist(done)), c(groups, "common"))

  stats <- lapply(setNames(nm = table_names), function(t) {
    s <- do.call(rbind, lapply(states, function(st) do.call(rbind, lapply(areas[[st]]$groups, function(gr) {
      c(gr[[t]]$accuracy, rank = gr[[t]]$rank, patches = length(gr[[t]]$patches),
        corrected = if (is.null(gr[[t]]$corr)) 0 else sum(gr[[t]]$corr$k1 != 0 | gr[[t]]$corr$k2 != 0),
        patchValues = sum(vapply(gr[[t]]$patches, function(p) length(p$ints), numeric(1))))
    }))))
    list(values = sum(s[, "n"]), pctSig4 = round(100 * sum(s[, "hits"]) / sum(s[, "n"]), 4),
         maxRelativeError = max(s[, "max_rel"]), rankMin = min(s[, "rank"]), rankMax = max(s[, "rank"]),
         rankMean = round(mean(s[, "rank"]), 2), patches = sum(s[, "patches"]), patchValues = sum(s[, "patchValues"]),
         corrected = sum(s[, "corrected"]))
  })
  manifest <- list(
    format = "tcp-policy-packed", formatVersion = 5L, source = source,
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    maxYear = opts$max_year, groups = I(groups), groupsInPath = groups_in_path, groupColumn = group_column,
    areas = I(sort(c(states, if (identical(us$mode, "derived")) "US"), method = "radix")), us = us$mode,
    files = list(common = "common.gz", group = "{group}.gz"),
    target = list(relativeError = opts$rel_tol, hitRate = opts$hit_rate, maxRelativeError = opts$max_rel,
                  noise = pack_noise, seriesFloor = opts$series_floor, ulpTolerance = opts$ulp_tolerance,
                  familyFloor = max(opts$family_floor), zeroFloor = opts$zero_floor, strict = opts$strict,
                  correctPx = opts$correct_px, correctColumns = if (opts$correct_px > 0) opts$correct_cols),
    quant = opts[c("q_coef", "q_scale", "q_fine", "order_coef", "order_scale", "order_fine")],
    stats = stats, bytes = lapply(bytes, as.numeric), totalBytes = sum(unlist(bytes)))
  # Leave out unset fields: jsonlite writes a NULL list element as {}, which the tool would read
  # as set (e.g. groupColumn: {} made it look for a grouping column that isn't there)
  manifest$target <- Filter(Negate(is.null), manifest$target)
  manifest <- Filter(Negate(is.null), manifest)
  writeLines(jsonlite::toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(dir, "manifest.json"))
  stats
}
