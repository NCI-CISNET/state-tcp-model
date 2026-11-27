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
# Files under the output folder (gzip data; named .gz.zip because the site's CloudFront function
# only serves known file extensions, and the browser detects gzip by its magic bytes):
#   manifest.json
#   {group}.gz.zip   (or {group}/{area}.gz.zip, one per area, when one file would be over
#                    split_bytes) "TCPP", uint32 LE header length, JSON header, then the sections it lists
#                    ({name: [offset, length]} from the end of the header): mask (fitted value
#                    changes with the tag or not; first differences), scale (e), coef (c), basis
#                    (v, float32 LE, jobs x rank, by job). Order in a section: area (file order),
#                    table, then (coef) component, fitted column, series.
#   common.gz.zip    same container: static values per area, table, column, series (sections
#                    staticSign, staticLog), and for a derived US the population weights by sex on
#                    the results rows (weightSign, weightLog).
#   Display target only (pack_display_opts()): group files have a patch section (per area and table:
#   count, then per patched scenario series the series id step, scenario, step's power of two (4096:
#   all 0) and the residuals as 2nd differences, added after the fit), and quant.zero: a scenario's
#   series whose values all stay below zero x the largest row scale of the series decodes as 0.
# The US is either stored like a state or (taxes) derived in the browser from the states: deaths
# and lyg summed, results weighted by population, as us_results.R computes them.

pack_sig4 <- 5e-5
pack_noise <- 1e-12
pack_patch_zero <- 4096L
pack_key_columns <- c("year", "age", "cohort", "policy_year")

pack_default_opts <- list(rel_tol = 5e-5, hit_rate = 0.995, max_rel = 0.005, max_year = 2100L,
                          q_coef = 1e-5, q_scale = 5e-5, q_fine = 2^-18, order_coef = 3L, order_scale = 3L,
                          order_fine = 3L, series_floor = 5e-5, ulp_tolerance = 2, gzip_level = 9L, workers = 8L,
                          split_bytes = 3e6, family_floor = 0, zero_floor = 0, strict = 0)

# Accuracy for what the app shows rather than the CSVs' printed digits, in two layers. A coarse
# fit allows errors up to family_floor x the largest value of a series over all scenarios (the
# cheapest of 0.05%, 0.2%, 0.5% and 1% per table), which is fine for the large scenarios but not for small
# ones; then every scenario's series still off by more than strict = 0.1% of its own largest value
# (its chart height) gets its residual stored (patches). Scenarios with next to no effect (below
# 0.1% of the series' largest over all scenarios) are drawn as flat zero lines.
pack_display_opts <- function(opts = pack_default_opts) {
  utils::modifyList(opts, list(rel_tol = 5e-4, series_floor = 2e-3, family_floor = c(5e-4, 2e-3, 5e-3, 1e-2),
                               zero_floor = 1e-3, max_rel = 0.05, strict = 1e-3))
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
    out[start[i] + k + 1] <- as.raw((u[i] %/% 128^k) %% 128 + ifelse(nb[i] > k + 1, 128, 0))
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
pack_layout <- function(lab, max_year) {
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
pack_fit <- function(X, opts, atol = 0, seg = NULL) {
  atol0 <- atol
  noise <- pack_noise * max(abs(X), 0)
  big <- abs(X) > noise
  # max_rel is checked on values large enough for it to mean something: atol / max_rel and 1% of
  # the series' largest (a value of 0.05 printed to 0.01 may decode as 0.06; every value counts in
  # hits).
  meaningful <- abs(X) > atol / opts$max_rel
  if (!is.null(seg) && length(X)) {
    smax <- matrix(apply(abs(X), 2, function(x) ave(x, seg, FUN = max)), nrow(X))
    meaningful <- meaningful & abs(X) > 0.01 * smax
    if (opts$series_floor > 0) atol <- pmax(atol, opts$series_floor * smax)
  }
  scale <- if (ncol(X)) apply(abs(X), 1, max) else numeric(nrow(X))
  live <- scale > noise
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
    if (!any(zthr > 0)) return(R)
    rmax <- matrix(apply(abs(R), 2, function(x) ave(x, seg, FUN = max)), nrow(R))
    R[rmax < zthr] <- 0
    R
  }
  score <- function(R, snapped = TRUE) {
    if (snapped) R <- snap(R)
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
    at <- function(r) {
      V <- matrix(pack_f32(basis[, seq_len(r)]), ncol(X), r)
      # Projection onto the (orthonormal) basis; least squares when job-scaled (not orthogonal).
      C <- round((if (job_scale) t(qr.solve(V, t(Dn))) else Dn %*% V) / q)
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
    u <- try_fit(FALSE, Inf, q)
    if (u$ok && ncol(u$V) <= 3) {
      f <- u
      break
    }
    j <- try_fit(TRUE, if (u$ok) ncol(u$V) - 1 else Inf, q)
    pick <- if (j$ok) j else u
    f <- better(f, pick)
    if (pick$ok) break
  }
  # Second layer: each scenario's series (a curve) still off by more than strict x its own largest
  # value (or its printed precision) after the fit gets its residual stored, in steps of a power of
  # two no larger than that, so every chart and its end value come out as the CSV's.
  patches <- NULL
  if (opts$strict > 0 && !is.null(seg) && length(X)) {
    R <- matrix(0, nrow(X), ncol(X))
    if (ncol(f$V)) R[live, ] <- (f$C * f$q) %*% t(f$V) * s
    R <- snap(R)
    own <- matrix(apply(abs(X), 2, function(x) ave(x, seg, FUN = max)), nrow(X))
    tol <- pmax(atol0, opts$strict * own)
    ok <- abs(R - X) <= tol | (R == 0 & own < 2 * zthr)
    bad <- which(!matrix(apply(ok, 2, function(o) tapply(o, seg, all)), ncol = ncol(X)), arr.ind = TRUE)
    segs <- sort(unique(seg))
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
    f$a <- score(R, snapped = FALSE)
  }
  list(live = live, e = e, C = f$C, V = f$V, rank = ncol(f$V), accuracy = f$a, q_coef = f$q, patches = patches)
}

# With patches (strict > 0) the base fit can be coarser or finer: a looser family floor means a
# lower rank and more patched series. Fits once per family floor (opts$family_floor may list
# several) and keeps the one with the fewest encoded bytes (coefficients, basis and patches, before
# gzip).
pack_fit_cheapest <- function(X, opts, atol, seg) {
  if (length(opts$family_floor) < 2) return(pack_fit(X, opts, atol, seg))
  best <- NULL
  for (ff in opts$family_floor) {
    f <- pack_fit(X, utils::modifyList(opts, list(family_floor = ff)), atol, seg)
    sl <- seg[f$live]
    coef_bytes <- sum(vapply(seq_len(f$rank), function(k) length(pack_varints(pack_diff(f$C[, k], sl, opts$order_coef))), numeric(1)))
    patch_bytes <- sum(vapply(f$patches, function(p) length(pack_varints(c(1, p$job, p$e, pack_diff(p$ints, rep(0L, length(p$ints)), 2)))), numeric(1)))
    f$cost <- coef_bytes + 4 * ncol(X) * f$rank + patch_bytes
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

# One area, fitted. tables[[group]][[table]] = list(labels = the CSV key columns (character),
# values = one matrix per distinct scenario (job) with the CSV's value columns, ulp = optional, the
# same shape, each value's last printed digit, see pack_ulp()), tags[[table]],
# tag_job[[table]] (0-based job per tag). Returns, per group and table, the fit with its layout,
# and per table the static values on the union of its rows.
pack_area <- function(tables, tags, tag_job, opts) {
  groups <- names(tables)
  table_names <- names(tables[[1]])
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
    for (g in groups) {
      tab <- tables[[g]][[t]]
      lay <- lays[[g]]
      rows <- lay$keep[lay$canon]
      X <- vapply(tab$values, function(v) as.vector(pack_stored(v, spec)[rows, fitted, drop = FALSE]), numeric(length(rows) * length(fitted)))
      if (!is.matrix(X)) X <- matrix(X, ncol = length(tab$values))
      X[is.na(X)] <- 0
      atol <- 0
      if (!is.null(tab$ulp)) {
        atol <- vapply(tab$ulp, function(u) as.vector(pack_stored_atol(u, spec)[rows, fitted, drop = FALSE]), numeric(length(rows) * length(fitted)))
        atol <- opts$ulp_tolerance * matrix(atol, ncol = length(tab$ulp))
      }
      seg <- rep(seq_along(fitted) - 1L, each = length(rows)) * nrow(lay$series) + lay$seg
      fit <- pack_fit_cheapest(X, opts, atol, seg)
      e <- rep(NA_real_, nrow(X))
      e[fit$live] <- fit$e
      C <- matrix(NA_real_, nrow(X), fit$rank)
      C[fit$live, ] <- fit$C
      out$groups[[g]][[t]] <- list(rank = fit$rank, jobs = ncol(X), accuracy = fit$accuracy, layout = lay, q_coef = fit$q_coef,
                                   fitted = fitted, spec = spec, seg = seg,
                                   live = fit$live, e = e, C = C, V = fit$V, patches = fit$patches)
    }
    out$static[[t]] <- list(columns = static, labels = if (length(static)) union$labels,
                            values = if (length(static)) union$values[, static, drop = FALSE])
  }
  out
}

# Encodes one table of one group for all areas, in file order. Each component (e, then c_1 ..
# c_rank) is stored as its own differences, or as the differences of its residual against an
# earlier area's same component (same fitted columns, where that area's value changes too),
# whichever looks smaller; refs gives the choice per component (0-based area index, or -1).
pack_encode_table <- function(fits, opts) {
  cost <- function(d) sum(log2(1 + abs(d)))
  lapply(seq_along(fits), function(i) {
    f <- fits[[i]]
    live <- f$live
    sl <- f$seg[live]
    comp <- function(g, k) if (k == 1) g$e else g$C[, k - 1]
    streams <- list()
    refs <- integer(0)
    for (k in seq_len(1 + f$rank)) {
      ord <- if (k == 1) opts$order_scale else opts$order_coef
      x <- comp(f, k)
      best <- pack_diff(x[live], sl, ord)
      best_cost <- cost(best)
      ref <- -1L
      for (m in seq_len(i - 1)) {
        g <- fits[[m]]
        if (k > 1 + g$rank || !identical(g$fitted, f$fitted) || length(g$live) != length(live)) next
        y <- comp(g, k)
        d <- pack_diff((x - ifelse(is.na(y), 0, y))[live], sl, ord)
        cd <- cost(d)
        if (cd < best_cost) {
          best <- d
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
pack_write <- function(dir, areas, prefixes, us, groups_in_path, opts, source = "tcp-model-code R-fast") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  # Areas in order of mean baseline (the first static or fitted baseline), so neighbours are
  # similar for the cross-area prediction.
  level <- vapply(areas, function(a) {
    s <- Filter(function(x) length(x$columns), a$static)
    if (length(s)) mean(abs(s[[1]]$values[, 1]), na.rm = TRUE) else 0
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

  # One group's file for the given areas (all, or one when split), returns its size.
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
      list(prefix = prefixes[[t]], keys = I(keys), output = I(f$spec$output), pairs = I(f$spec$pairs),
           fitted = I(f$fitted), tags = if (!same_tags) I(all_tags[[t]]), rows = length(lay$canon),
           series = pack_series_json(lay$series), order = pack_runs(lay$pos),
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
                  rank = f$rank, ref = I(enc[[t]][[st]]$refs), qCoef = if (f$q_coef != opts$q_coef) f$q_coef,
                  order = if (!identical(own, ref$groups[[g]][[t]]$layout$pos)) pack_runs(own))
           }))
    })
    sec <- function(name) unlist(lapply(file_areas, function(st) lapply(table_names, function(t) enc[[t]][[st]][[name]])), use.names = FALSE)
    header <- list(format = "tcp-policy-packed", formatVersion = 4L, file = "group", group = g, maxYear = opts$max_year,
                   quant = c(list(coef = opts$q_coef, scale = opts$q_scale, orderCoef = opts$order_coef, orderScale = opts$order_scale),
                             if (opts$zero_floor > 0) list(zero = opts$zero_floor)),
                   tags = if (same_tags) I(all_tags[[1]]), tables = tables, areas = area_hdr)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    sections <- list(mask = sec("mask"), scale = sec("scale"), coef = sec("coef"), basis = sec("basis"))
    if (opts$strict > 0) sections$patch <- sec("patch")
    pack_write_file(path, header, sections, opts)
  }
  # Each group is one file or, when any would be over split_bytes (and the US is not built from the
  # states, which needs them all), one file per area so a view loads only its area.
  cores <- if (.Platform$OS.type == "unix") max(1L, min(opts$workers, length(groups))) else 1L
  run <- function(f) {
    done <- parallel::mclapply(groups, function(g) tryCatch(f(g), error = function(e) e), mc.cores = cores)
    for (d in done) if (inherits(d, "error") || inherits(d, "try-error")) stop("writing a group failed: ", conditionMessage(d))
    setNames(as.list(unlist(done)), groups)
  }
  bytes <- run(function(g) write_group_file(g, states, file.path(dir, paste0(g, ".gz.zip"))))
  split <- any(unlist(bytes) > opts$split_bytes) && !identical(us$mode, "derived")
  if (split) {
    unlink(file.path(dir, paste0(groups, ".gz.zip")))
    bytes <- run(function(g) sum(vapply(states, function(st) write_group_file(g, st, file.path(dir, g, paste0(st, ".gz.zip"))), numeric(1))))
  }

  # Common file: static values per area and table, and the US weights.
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
  header <- list(format = "tcp-policy-packed", formatVersion = 4L, file = "common", maxYear = opts$max_year,
                 quant = list(fine = opts$q_fine, orderFine = opts$order_fine),
                 tables = lapply(Filter(Negate(is.null), static_tables), `[[`, "json"),
                 areas = lapply(states, function(st) list(area = st, static = lapply(setNames(nm = table_names), function(t) I(areas[[st]]$static[[t]]$columns)))),
                 weights = weights_hdr)
  bytes$common <- pack_write_file(file.path(dir, "common.gz.zip"), header, sections, opts)

  stats <- lapply(setNames(nm = table_names), function(t) {
    s <- do.call(rbind, lapply(states, function(st) do.call(rbind, lapply(areas[[st]]$groups, function(gr) {
      c(gr[[t]]$accuracy, rank = gr[[t]]$rank, patches = length(gr[[t]]$patches),
        patchValues = sum(vapply(gr[[t]]$patches, function(p) length(p$ints), numeric(1))))
    }))))
    list(values = sum(s[, "n"]), pctSig4 = round(100 * sum(s[, "hits"]) / sum(s[, "n"]), 4),
         maxRelativeError = max(s[, "max_rel"]), rankMin = min(s[, "rank"]), rankMax = max(s[, "rank"]),
         rankMean = round(mean(s[, "rank"]), 2), patches = sum(s[, "patches"]), patchValues = sum(s[, "patchValues"]))
  })
  manifest <- list(
    format = "tcp-policy-packed", formatVersion = 4L, source = source,
    created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    maxYear = opts$max_year, groups = I(groups), groupsInPath = groups_in_path,
    areas = I(sort(c(states, if (identical(us$mode, "derived")) "US"), method = "radix")), us = us$mode,
    files = list(common = "common.gz.zip", group = if (split) "{group}/{area}.gz.zip" else "{group}.gz.zip"),
    target = list(relativeError = opts$rel_tol, hitRate = opts$hit_rate, maxRelativeError = opts$max_rel,
                  noise = pack_noise, seriesFloor = opts$series_floor, ulpTolerance = opts$ulp_tolerance,
                  familyFloor = max(opts$family_floor), zeroFloor = opts$zero_floor, strict = opts$strict),
    quant = opts[c("q_coef", "q_scale", "q_fine", "order_coef", "order_scale", "order_fine")],
    stats = stats, bytes = lapply(bytes, as.numeric), totalBytes = sum(unlist(bytes)))
  writeLines(jsonlite::toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(dir, "manifest.json"))
  stats
}
