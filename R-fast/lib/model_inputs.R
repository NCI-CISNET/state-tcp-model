# Packed model inputs: every state's inputs to the cohort model in one small file
# (data/model_inputs/state_inputs.rds, written by tools/pack_model_inputs.R), in place of the
# folder of .RData files (state_inputs/: mort_rates/p.mort_XX, smk_XX, pop_XX, le_XX, ~931 MB).
#
# What is kept: only what the model reads (get_state() in tcp_fast.R), per state and sex, as arrays
# over ages 0-99:
#   NS, CS   never / current smoker mortality probability, by birth cohort 1808-2100. Cohorts from
#            1908 are the age x cohort (_AC) inputs; the age x year (_AP) inputs are the same values
#            sheared (year = cohort + age), plus a triangle of cohorts born before 1908 (the ages
#            they reach from 1908 on), which is where cohorts 1808-1907 come from.
#   YSQ      former smoker mortality by years since quit (1-40), stored as its share of the current
#            smoker excess, s = (YSQ - NS) / (CS - NS), in [0, 1] (0 where CS = NS: YSQ = NS there).
#   init, cess   initiation and cessation probabilities, by birth cohort 1908-2100.
#   LE, census   never-smoker life expectancy and census population, by calendar year 1908-2100.
# Not kept: columns 1-4 of the _AC arrays other than birth year and age (never read), the *FS*
# (former smoker) matrices, and smk_XX's never / current / former prevalence matrices.
#
# Encoding (lossy, set by `step`, 1e-4 by default): probabilities, life expectancies and
# populations as round(log(x) / step) (relative error <= step / 2; exact zeros kept), the YSQ
# share as round(s / step), as int32 little-endian. Cells outside the data (cohorts before 1908 at
# ages they reach before 1908) repeat the cohort's first value and decode to NA.
#   - NS, CS, init, cess, LE, census: delta-coded along age, then along cohort (neighbouring
#     cohorts' curves are alike, later ones often identical); one xz stream per state.
#   - YSQ share: delta-coded along age; every state in one xz stream per sex, since many states
#     share exactly the same values (one stream is ~40% smaller than one per state). It is decoded
#     once per process (load_model_inputs(); call it before forking workers so they share it).
# The decoded values are the same as format version 1's; only the coding differs.
#
# File: an R list (saveRDS, uncompressed, since the payloads are already xz):
#   format = "tcp-model-inputs", version = 2, step, ages, cohorts (the 1808-2100 grid),
#   ysq_years (40), dimnames (the original objects' names), states (one entry per two-letter state,
#   in file order: list(fips, md5 of the payload, payload = raw xz)) and ysq = list(M = ..., F = ...),
#   each list(md5, payload = raw xz) holding every state's YSQ share for that sex, in state order.
#   manifest.json beside it describes the source files and the round-trip accuracy.

mi_format <- "tcp-model-inputs"
mi_version <- 2L
mi_ages <- 0:99
mi_cohorts <- 1808:2100          # grid over all cohorts in the inputs (AP triangle included)
mi_first <- 1908L                # first cohort (and first year) of the _AC / _AP inputs
mi_last <- 2100L
mi_nysq <- 40L
mi_zero <- -2^30                 # code for an exact zero in a log-coded array
mi_nA <- length(mi_ages)
mi_nG <- length(mi_cohorts)
mi_ac_cols <- which(mi_cohorts >= mi_first)
mi_nC <- length(mi_ac_cols)      # 193
mi_log_keys <- c("NS", "CS", "init", "cess", "LE", "census")

# Every _AP cell (age, year 1908-2100), column-major: its age row and its cohort's grid column.
mi_ap_cells <- local({
  a <- rep(mi_ages, times = mi_last - mi_first + 1)
  y <- rep(mi_first:mi_last, each = mi_nA)
  cbind(age = a + 1L, coh = y - a - mi_cohorts[1] + 1L)
})
# Grid cells that hold data: cohorts from 1908 at every age; earlier cohorts at ages from 1908 on.
mi_defined <- local({
  m <- matrix(FALSE, mi_nA, mi_nG)
  m[, mi_ac_cols] <- TRUE
  m[mi_ap_cells] <- TRUE
  m
})

# ---- reading the .RData inputs ---------------------------------------------------------------------

# The four .RData files of one state (fipscode "06") under data_dir/state_inputs.
mi_rdata_files <- function(data_dir, fipscode) {
  file.path(data_dir, "state_inputs", c(file.path("mort_rates", paste0("p.mort_", fipscode, ".RData")),
                                        paste0(c("smk_", "pop_", "le_"), fipscode, ".RData")))
}

# One state's .RData inputs, loaded into an environment.
mi_load_rdata <- function(data_dir, fipscode) {
  e <- new.env()
  for (f in mi_rdata_files(data_dir, fipscode)) load(f, envir = e)
  e
}

# The used inputs of one state as grid arrays (see the top of this file): list(M = ..., F = ...).
mi_extract <- function(e) {
  ac_matrix <- function(x) {                          # 19300 x 5 (x J), long -> 100 x 193 (x J)
    k <- if (length(dim(x)) == 3) x[, 1:2, 1] else x[, 1:2]
    i <- cbind(k[, 2] + 1, k[, 1] - mi_first + 1)
    if (any(i[, 1] < 1 | i[, 1] > mi_nA | i[, 2] < 1 | i[, 2] > mi_nC) || anyDuplicated(i) || nrow(i) != mi_nA * mi_nC)
      stop("unexpected age x cohort layout")
    if (length(dim(x)) == 2) { m <- matrix(NA_real_, mi_nA, mi_nC); m[i] <- x[, 5]; return(m) }
    a <- array(NA_real_, c(mi_nA, mi_nC, dim(x)[3]))
    for (j in seq_len(dim(x)[3])) a[cbind(i, j)] <- x[, 5, j]
    a
  }
  grid <- function(ac, ap) {                          # AC values plus the AP-only triangle
    J <- if (length(dim(ap)) == 3) dim(ap)[3] else 1L
    g <- array(NA_real_, c(mi_nA, mi_nG, J))
    g[, mi_ac_cols, ] <- ac
    idx <- cbind(mi_ap_cells[rep(seq_len(nrow(mi_ap_cells)), J), ], rep(seq_len(J), each = nrow(mi_ap_cells)))
    # Where both exist, the _AP value must be the _AC value (the same input, sheared).
    have <- !is.na(g[idx])
    if (!identical(g[idx][have], as.vector(ap)[have])) stop("_AP inputs differ from the sheared _AC inputs")
    g[idx] <- as.vector(ap)
    if (anyNA(g[rep(mi_defined, J)])) stop("missing mortality values")
    if (J == 1) g[, , 1] else g
  }
  sapply(c("M", "F"), function(g) {
    p <- function(n) get(sprintf(n, g), e)
    d <- list(NS = grid(ac_matrix(p("m_p_%s.mortNS_AC")), p("m_p_%s.mortNS_AP")),
              CS = grid(ac_matrix(p("m_p_%s.mortCS_AC")), p("m_p_%s.mortCS_AP")),
              YSQ = grid(ac_matrix(p("a_p_%s.mortYSQ_AC")), p("a_p_%s.mortYSQ_AP")),
              init = unname(p("m_%s.initAC")), cess = unname(p("m_%s.cessAC")), LE = unname(p("m_%s.NS.LE")),
              census = unname(as.matrix(p("df_%s.census_data"))))
    if (dim(d$YSQ)[3] != mi_nysq) stop("expected ", mi_nysq, " years since quit")
    for (k in c("init", "cess", "LE", "census")) {
      if (!identical(dim(d[[k]]), c(mi_nA, mi_nC))) stop(k, ": expected 100 ages x 193 cohorts")
    }
    for (k in names(d)) if (any(d[[k]] < 0, na.rm = TRUE)) stop(k, ": negative values")
    d
  }, simplify = FALSE)
}

# The names the original objects carry (the same for every state), kept in the packed file.
mi_dimnames <- function(e) {
  list(initAC = dimnames(e$m_M.initAC), NS.LE = dimnames(e$m_M.NS.LE),
       census_names = names(e$df_M.census_data), census_rows = rownames(e$df_M.census_data),
       ac_cols = colnames(e$m_p_M.mortNS_AC))
}

# ---- encode / decode -------------------------------------------------------------------------------

# Share of the current smoker excess, (YSQ - NS) / (CS - NS), as (age*cohort) x 40; 0 where CS = NS.
mi_ysq_share <- function(d) {
  ex <- as.vector(d$CS - d$NS)
  sh <- (matrix(d$YSQ, ncol = mi_nysq) - as.vector(d$NS)) / ex
  none <- which(!(abs(ex) > 0))
  if (length(none)) {
    dev <- abs(matrix(d$YSQ, ncol = mi_nysq)[none, , drop = FALSE] - as.vector(d$NS)[none])
    if (any(dev > 0, na.rm = TRUE)) stop("former smoker mortality differs from never smoker mortality where current = never")
    sh[none, ] <- 0
  }
  if (any(sh < -1e-9 | sh > 1 + 1e-9, na.rm = TRUE)) stop("former smoker mortality outside never..current")
  sh
}

# Cells outside the data take the value of their column's first cell with data (0 for a column
# with none), so they add nothing to the deltas.
mi_fill <- function(q, defined) {
  q <- matrix(q, mi_nA)
  if (!is.null(defined)) {
    def <- matrix(defined, mi_nA)
    first <- max.col(t(def) * 1, ties.method = "first")
    fill <- q[cbind(first, seq_len(ncol(q)))]
    fill[!colSums(def)] <- 0
    q[!def] <- rep(fill, each = mi_nA)[!def]
  }
  q
}
# Deltas along age (rows) of an ages x columns matrix, and optionally then along columns (cohorts).
mi_delta <- function(q, defined, cohort = FALSE) {
  q <- mi_fill(q, defined)
  d <- rbind(q[1, ], q[-1, , drop = FALSE] - q[-mi_nA, , drop = FALSE])
  if (cohort) d <- cbind(d[, 1], d[, -1, drop = FALSE] - d[, -ncol(d), drop = FALSE])
  as.integer(d)
}
# Cumulative sums down each column of a matrix (exact: |values| < 2^53).
mi_colcumsum <- function(M) {
  cs <- matrix(cumsum(as.numeric(M)), nrow(M))
  cs - rep(c(0, cs[nrow(M), -ncol(cs)]), each = nrow(M))
}
mi_undelta <- function(v, cohort = FALSE, nc = length(v) / mi_nA) {
  d <- matrix(v, mi_nA)
  if (cohort) d <- t(mi_colcumsum(t(d)))
  mi_colcumsum(d)
}

mi_qlog <- function(x, step) {
  q <- round(log(x) / step)
  q[x == 0] <- mi_zero
  q
}
mi_dlog <- function(q, step) {
  x <- exp(q * step)
  x[q == mi_zero] <- 0
  x
}

# The arrays in one sex's part of a state payload, in order, with their lengths; YSQ is separate.
mi_parts <- c(NS = mi_nA * mi_nG, CS = mi_nA * mi_nG,
              init = mi_nA * mi_nC, cess = mi_nA * mi_nC, LE = mi_nA * mi_nC, census = mi_nA * mi_nC)
mi_ysq_len <- mi_nA * mi_nG * mi_nysq
mi_xz <- function(ints) memCompress(writeBin(as.integer(ints), raw(), size = 4, endian = "little"), "xz")
mi_unxz <- function(payload, n) {
  ints <- readBin(memDecompress(payload, "xz"), "integer", n, size = 4, endian = "little")
  if (length(ints) != n) stop("packed model inputs: payload has the wrong length")
  ints
}

# One state's grid arrays (mi_extract()) -> list(payload = raw xz of everything but YSQ,
# ysq = list(M = ints, F = ints): the YSQ share integers, delta-coded, for the shared streams).
mi_encode <- function(D, step) {
  ints <- unlist(lapply(D[c("M", "F")], function(d) {
    list(mi_delta(mi_qlog(d$NS, step), mi_defined, TRUE), mi_delta(mi_qlog(d$CS, step), mi_defined, TRUE),
         mi_delta(mi_qlog(d$init, step), NULL, TRUE), mi_delta(mi_qlog(d$cess, step), NULL, TRUE),
         mi_delta(mi_qlog(d$LE, step), NULL, TRUE), mi_delta(mi_qlog(d$census, step), NULL, TRUE))
  }), use.names = FALSE)
  if (anyNA(ints) || length(ints) != 2 * sum(mi_parts)) stop("encoding failed")
  ysq <- lapply(D[c("M", "F")], function(d) {
    v <- mi_delta(round(mi_ysq_share(d) / step), rep(mi_defined, mi_nysq))
    if (anyNA(v) || length(v) != mi_ysq_len) stop("encoding failed (YSQ)")
    v
  })
  list(payload = mi_xz(ints), ysq = ysq)
}

# One state's payload and its YSQ share integers (still delta-coded) -> the grid arrays (cells
# outside the data are NA).
# ysq_raw: ysq already undelta-ed (the per-state cache, mi_ysq_read()).
mi_decode <- function(payload, ysq, step, ysq_raw = FALSE) {
  ints <- mi_unxz(payload, 2 * sum(mi_parts))
  # The compiled version (cohort_kernel.cpp, loaded by tcp_fast.R's load_kernel()): the same values.
  if (exists(".kernel") && exists("mi_decode_cpp", envir = .kernel, inherits = FALSE)) {
    return(.kernel$mi_decode_cpp(ints, lapply(ysq, as.integer), step, ysq_raw, mi_defined, mi_nA, mi_nG, mi_nC, mi_nysq, mi_zero))
  }
  ends <- cumsum(rep(mi_parts, 2))
  part <- function(i) mi_undelta(ints[(ends[i] - rep(mi_parts, 2)[i] + 1):ends[i]], cohort = TRUE)
  sapply(c("M", "F"), function(g) {
    o <- if (g == "M") 0 else length(mi_parts)
    NS <- mi_dlog(part(o + 1), step); CS <- mi_dlog(part(o + 2), step)
    NS[!mi_defined] <- NA; CS[!mi_defined] <- NA
    sh <- (if (ysq_raw) matrix(ysq[[g]], mi_nA) else mi_undelta(ysq[[g]])) * step
    YSQ <- array(as.vector(NS) + sh * as.vector(CS - NS), c(mi_nA, mi_nG, mi_nysq))
    list(NS = NS, CS = CS, YSQ = YSQ, init = mi_dlog(part(o + 3), step), cess = mi_dlog(part(o + 4), step),
         LE = mi_dlog(part(o + 5), step), census = mi_dlog(part(o + 6), step))
  }, simplify = FALSE)
}

# A grid array's cohorts startbc:endbc (age x cohort (x J)), and its age x year 1908-2100 view.
mi_ac <- function(g) if (length(dim(g)) == 3) g[, mi_ac_cols, ] else g[, mi_ac_cols]
mi_ap_lin <- mi_ap_cells[, "age"] + (mi_ap_cells[, "coh"] - 1L) * mi_nA   # as linear positions in the grid
mi_ap <- function(g) {
  J <- if (length(dim(g)) == 3) dim(g)[3] else 1L
  v <- as.vector(g)[rep(mi_ap_lin, J) + rep((seq_len(J) - 1L) * (mi_nA * mi_nG), each = length(mi_ap_lin))]
  if (J == 1) matrix(v, mi_nA, mi_nC) else array(v, c(mi_nA, mi_nC, J))
}
mi_census <- function(d, dn) {
  census <- as.data.frame(d$census)
  names(census) <- dn$census_names
  rownames(census) <- dn$census_rows
  census
}

# Grid arrays -> an environment holding the objects get_state() reads, as the .RData files hold
# them: the _AC mortality in long form (birth year, age, -, -, value; cohort by cohort, ages in
# order), the _AP mortality as age x year, and the smoking, life expectancy and census inputs.
mi_env <- function(D, dn) {
  e <- new.env()
  long <- function(m) {                               # 100 x 193 (x J) -> 19300 x 5 (x J)
    J <- if (length(dim(m)) == 3) dim(m)[3] else 1L
    a <- array(NA_real_, c(mi_nA * mi_nC, 5, J))
    a[, 1, ] <- rep(mi_first:mi_last, each = mi_nA)
    a[, 2, ] <- mi_ages
    a[, 5, ] <- m
    if (J == 1) { a <- a[, , 1]; colnames(a) <- dn$ac_cols }
    a
  }
  for (g in c("M", "F")) {
    d <- D[[g]]
    assign(sprintf("m_p_%s.mortNS_AC", g), long(mi_ac(d$NS)), e)
    assign(sprintf("m_p_%s.mortCS_AC", g), long(mi_ac(d$CS)), e)
    assign(sprintf("a_p_%s.mortYSQ_AC", g), long(mi_ac(d$YSQ)), e)
    assign(sprintf("m_p_%s.mortNS_AP", g), mi_ap(d$NS), e)
    assign(sprintf("m_p_%s.mortCS_AP", g), mi_ap(d$CS), e)
    assign(sprintf("a_p_%s.mortYSQ_AP", g), mi_ap(d$YSQ), e)
    assign(sprintf("m_%s.initAC", g), structure(d$init, dimnames = dn$initAC), e)
    assign(sprintf("m_%s.cessAC", g), structure(d$cess, dimnames = dn$initAC), e)
    assign(sprintf("m_%s.NS.LE", g), structure(d$LE, dimnames = dn$NS.LE), e)
    assign(sprintf("df_%s.census_data", g), mi_census(d, dn), e)
  }
  e
}

# One sex's inputs as get_state() uses them, straight from the grid arrays: the same values as
# mi_env() then get_state()'s parsing of the long form, without building the long form. mort_ac
# holds the death probabilities by age x cohort (startbc:endbc), YSQ as age x cohort x years
# since quit.
mi_sex_inputs <- function(d, dn) {
  list(initAC = structure(d$init, dimnames = dn$initAC), cessAC = structure(d$cess, dimnames = dn$initAC),
       NS.LE = structure(d$LE, dimnames = dn$NS.LE), census = mi_census(d, dn),
       mort_ac = list(NS = unname(mi_ac(d$NS)), CS = unname(mi_ac(d$CS)), YSQ = unname(mi_ac(d$YSQ))),
       NS_AP = mi_ap(d$NS), CS_AP = mi_ap(d$CS), YSQ_AP = mi_ap(d$YSQ))
}

# ---- the packed file ---------------------------------------------------------------------------------

.mi_cache <- new.env()

read_model_inputs <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  key <- paste(path, file.mtime(path), file.size(path))
  if (!identical(.mi_cache$key, key)) {
    x <- readRDS(path)
    if (!identical(x$format, mi_format)) stop(path, " is not a packed model inputs file")
    if (!identical(as.integer(x$version), mi_version)) {
      stop(path, ": format version ", x$version, "; this code reads version ", mi_version,
           " (rebuild it with R-fast/tools/pack_model_inputs.R)")
    }
    if (!identical(as.integer(x$cohorts), mi_cohorts) || !identical(as.integer(x$ages), mi_ages)) stop(path, ": unexpected grid")
    .mi_cache$key <- key
    .mi_cache$x <- x
    .mi_cache$ysq <- NULL
    .mi_cache$ysq_dir <- NULL
  }
  .mi_cache$x
}

# The packed file with its shared YSQ streams decoded (integers, still delta-coded: ~0.5 GB, a few
# seconds). Called before forking workers, they share it.
#
# With cache = TRUE the decoded integers are also kept per state in the user cache
# (tools::R_user_dir("tcp_fast", "cache")/model_inputs/<md5 of the file>, ~160 MB): later runs
# skip the decoding here, and each process reads only its own states' integers (mi_ysq_read()).
load_model_inputs <- function(path, cache = TRUE) {
  x <- read_model_inputs(path)
  if (!is.null(.mi_cache$ysq) || !is.null(.mi_cache$ysq_dir)) return(x)
  dir <- if (cache) file.path(tools::R_user_dir("tcp_fast", "cache"), "model_inputs", unname(tools::md5sum(path)))
  if (!is.null(dir) && file.exists(file.path(dir, "complete"))) {
    .mi_cache$ysq_dir <- dir
    return(x)
  }
  {
    n <- length(x$states)
    unpack <- function(s) matrix(mi_unxz(s$payload, n * mi_ysq_len), mi_ysq_len)
    # The two streams take ~0.5 s each: the women's in a forked process while this one does the men's.
    job <- if (.Platform$OS.type == "unix") parallel::mcparallel(unpack(x$ysq$F))
    M <- unpack(x$ysq$M)
    F <- if (is.null(job)) unpack(x$ysq$F) else parallel::mccollect(job)[[1]]
    if (!is.matrix(F)) stop("packed model inputs: decoding the YSQ stream failed: ", as.character(F))
    .mi_cache$ysq <- list(M = M, F = F)
    if (!is.null(dir)) try(mi_ysq_write(dir, x, .mi_cache$ysq), silent = TRUE)
  }
  x
}

# The per-state cache files: per state, the men's then the women's undelta-ed YSQ share integers
# as int16 (they fit: shares of at most 1 in steps of 1e-4), "complete" written last.
mi_ysq_file <- function(dir, fips) file.path(dir, paste0("ysq_", fips, ".bin"))
mi_ysq_write <- function(dir, x, ysq) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(x$states)) {
    u <- c(mi_undelta(ysq$M[, i]), mi_undelta(ysq$F[, i]))
    if (anyNA(u) || any(abs(u) > 32767)) stop("YSQ integers do not fit int16")
    tmp <- tempfile("ysq", dir)
    writeBin(as.integer(u), tmp, size = 2, endian = "little")
    file.rename(tmp, mi_ysq_file(dir, x$states[[i]]$fips))
  }
  writeLines("1", file.path(dir, "complete"))
}
mi_ysq_read <- function(dir, fips) {
  f <- mi_ysq_file(dir, fips)
  r <- readBin(f, "raw", 4 * mi_ysq_len)
  if (length(r) != 4 * mi_ysq_len) stop("model inputs cache file ", f, " is incomplete; delete ", dirname(f))
  if (exists(".kernel") && exists("mi_int16_cpp", envir = .kernel, inherits = FALSE)) return(.kernel$mi_int16_cpp(r, mi_ysq_len))
  # Read as raw first: readBin() of int16 straight from a file is ~5x slower.
  u <- readBin(r, "integer", 2 * mi_ysq_len, size = 2, signed = TRUE, endian = "little")
  if (length(u) != 2 * mi_ysq_len) stop("model inputs cache file ", f, " is incomplete; delete ", dirname(f))
  list(M = u[seq_len(mi_ysq_len)], F = u[mi_ysq_len + seq_len(mi_ysq_len)])
}

# One state's grid arrays (cells outside the data NA) from the packed file.
mi_state_arrays <- function(path, fipscode) {
  x <- load_model_inputs(path)
  i <- which(vapply(x$states, function(s) identical(s$fips, fipscode), TRUE))
  if (!length(i)) stop("no inputs for state FIPS ", fipscode, " in the packed model inputs")
  if (is.null(.mi_cache$ysq)) return(mi_decode(x$states[[i]]$payload, mi_ysq_read(.mi_cache$ysq_dir, fipscode), x$step, ysq_raw = TRUE))
  mi_decode(x$states[[i]]$payload, lapply(.mi_cache$ysq, function(m) m[, i]), x$step)
}

# One state's inputs from the packed file, per sex (mi_sex_inputs()).
state_inputs_packed <- function(src, fipscode) {
  D <- mi_state_arrays(src, fipscode)
  dn <- read_model_inputs(src)$dimnames
  lapply(D[c("M", "F")], mi_sex_inputs, dn)
}

# The model inputs of one state as an environment holding the original objects, from either a
# packed file (tools/pack_model_inputs.R) or a folder holding state_inputs/ with the .RData files.
state_inputs_env <- function(src, fipscode) {
  if (dir.exists(src)) return(mi_load_rdata(src, fipscode))
  if (!file.exists(src)) stop("model inputs not found: ", src, " (build them with R-fast/tools/pack_model_inputs.R)")
  mi_env(mi_state_arrays(src, fipscode), read_model_inputs(src)$dimnames)
}

# A hash of everything one state's inputs are, for cache keys.
state_inputs_hash <- function(src, fipscode) {
  if (dir.exists(src)) {
    return(paste(unname(tools::md5sum(mi_rdata_files(src, fipscode))), collapse = " "))
  }
  x <- read_model_inputs(src)
  st <- Filter(function(s) identical(s$fips, fipscode), x$states)
  if (!length(st)) stop("no inputs for state FIPS ", fipscode, " in the packed model inputs")
  paste(mi_format, x$version, format(x$step, digits = 17), st[[1]]$md5, x$ysq$M$md5, x$ysq$F$md5)
}
