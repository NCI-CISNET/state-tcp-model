# Fast, output-equivalent implementation of the cigarette-tax model in R/02_model_functions.R
# (runstates, generate_prevs, calculate_mort, generate_TCPoutput, tax_effectCalculation). Every
# arithmetic operation is performed in the same order as the original, so results are
# bit-identical; tools/check_equivalence.R checks this against the original code.
#
# How it differs from the original (none of these change any output):
#   - State inputs, mortality reshaping and the baseline (no-policy) run are computed once per
#     state and kept (get_state), instead of being reloaded and rerun for every scenario and policy
#     year. In the original, every runstates() call reran the baseline.
#   - The cohort model's loops over cohorts, ages and calendar years are replaced by vectorised
#     matrix operations (cohort_prevs, sad_ap), or by the compiled kernel in cohort_kernel.cpp
#     when load_kernel() succeeds. A runstates(full = FALSE) call takes ~6 ms against 5-8 s for
#     the original runstates() (measured by tools/check_equivalence.R).
#   - The cohort model no longer builds m_output (a character matrix nothing reads); it is NULL.
#   - runstates(full = FALSE) skips everything the TCP tool files do not use: the former-smoker
#     prevalence arrays, the never-smoker age-period matrix, df_mort.outputs and
#     df_CSprevs.by.state. Its prevalence objects hold only m_popAP and m_smokersAP, and its
#     baseline is run the same lean way.
#   - With the compiled kernel, a lean policy run starts from the baseline's compartments in the
#     year before the policy first changes any input, since every earlier year is the baseline's
#     (tcp_kernel()).
#   - tcp_tables() builds the same tables as generate_TCPoutput() for many scenarios of one state:
#     the row layout and baseline columns, which do not depend on the scenario, are computed once
#     per state and policy year. tcp_tables_scenario() gives the same tables straight from a
#     scenario's policy effects, with the kernel returning only the cells the tables read.
#   - generate_TCPoutput() only creates output directories when write_files = TRUE.

startbc <- 1908
endbc <- 2100
endyear <- 2200
cohyears <- endbc - startbc + 1
v_calyears <- 1:cohyears
v_stdbirths <- rep(1000000, times = 193)

# Age groups of the TCP tool tables: prevalence by age, and deaths avoided / life-years gained by
# age at death (rows of the age x calendar-year matrices are ages 0-99).
tcp_agegroups <- c("12-17", "18-24", "25-44", "45-64", "65p", "18-99")
tcp_agel <- c(12, 18, 25, 45, 65, 18)
tcp_ageu <- c(17, 24, 44, 64, 99, 99)
# Yearly sums of an age x year matrix over each age group: years x groups.
grp_colsums <- function(AP) {
  m <- vapply(seq_along(tcp_agegroups), function(k) colSums(AP[(tcp_agel[k]:tcp_ageu[k]) + 1, , drop = FALSE]),
              numeric(ncol(AP)))
  m <- matrix(m, nrow = ncol(AP))
  dimnames(m) <- list(colnames(AP), tcp_agegroups)
  m
}

# The dataset alone: usmap::statepop would load usmap's namespace (and rlang, cli), ~0.3 s.
statepop <- local({
  e <- new.env()
  utils::data("statepop", package = "usmap", envir = e)
  as.data.frame(e$statepop)
})

fips_to_abbr <- function(fips2) {
  fips2 <- sprintf("%02d", as.integer(fips2))
  abbr <- unname(setNames(statepop$abbr, statepop$fips)[fips2])
  if (is.na(abbr)) stop("Unknown state FIPS: ", fips2)
  abbr
}

abbr_to_fips <- function(abbr) {
  fips <- unname(setNames(statepop$fips, statepop$abbr)[toupper(abbr)])
  if (anyNA(fips)) stop("Unknown state abbreviation: ", paste(abbr[is.na(fips)], collapse = ", "))
  fips
}

# Cell (age r, cohort b) of an age-cohort matrix sits at (r, b + r - 1) of the age-period matrix;
# .ac_lin and .ap_lin are those cells' linear positions in each.
.nc <- cohyears
.r <- rep(1:100, times = .nc)
.b <- rep(1:.nc, each = 100)
.ap_lin <- .r + (.b + .r - 2) * 100
.ac_lin <- .r + (.b - 1) * 100
.ap_lin3 <- rep(.ap_lin, 40) + rep((0:39) * 100 * (.nc + 100), each = length(.ap_lin))
.ap_years <- as.character(startbc:endyear)
.ac_dimnames <- list(as.character(0:99), as.character(startbc:endbc))

# Index sets for ap_to_ac() on the 100 x 193 SAD/YLL matrices.
.ac_c <- rep(1:.nc, each = 100)
.ac_ok <- .ac_c + .r - 1 <= .nc
.ac_tail <- !.ac_ok & .r >= 3
.ac_ok_dst <- (.r + (.ac_c - 1) * 100)[.ac_ok]
.ac_ok_src <- (.r + (.ac_c + .r - 2) * 100)[.ac_ok]
.ac_tail_dst <- (.r + (.ac_c - 1) * 100)[.ac_tail]
.ac_tail_src <- (.r + (.r - 3) * 100)[.ac_tail]

# Former-smoker compartments are held as a (cohort x years-since-quit) by age matrix in the
# R recurrence so each age step reads and writes one contiguous column.
.fs_shift <- 1:(38 * .nc)
.fs_39 <- 38 * .nc + 1:.nc
.fs_40 <- 39 * .nc + 1:.nc


#===============================================================================
# Optional compiled kernel
#===============================================================================

.kernel <- new.env()

load_kernel <- function(cpp_path, cache_dir = tools::R_user_dir("tcp_fast", "cache")) {
  ok <- tryCatch({
    old <- Sys.getenv("PKG_CXXFLAGS")
    Sys.setenv(PKG_CXXFLAGS = paste(old, "-ffp-contract=off"))
    on.exit(Sys.setenv(PKG_CXXFLAGS = old), add = TRUE)
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    Rcpp::sourceCpp(cpp_path, env = .kernel, cacheDir = cache_dir)
    TRUE
  }, error = function(e) {
    message("cohort_kernel.cpp could not be compiled, using the R implementation: ", conditionMessage(e))
    FALSE
  })
  invisible(ok)
}

use_kernel <- function() {
  isTRUE(getOption("tcp_fast.kernel", TRUE)) && exists("cohort_kernel", envir = .kernel, inherits = FALSE)
}


#===============================================================================
# State inputs and baseline, cached per process
#===============================================================================

.cache <- new.env()

# Survival probabilities (1 - death probability) by age and cohort: survNS_ac and survCS_ac are
# age x cohort, and survYSQ_jt is years since quit x age x cohort, the kernel's layout for former
# smokers. The R recurrence's layouts are added by r_layouts() when it runs.
prepare_mortality <- function(p_mortNS_AC, p_mortCS_AC, p_mortYSQ_AC) {
  cohs <- startbc:endbc
  # Each cohort's rows, in file order (as split() by cohort gives them).
  cohort_rows <- function(coh) {
    code <- match(as.character(coh), as.character(cohs))
    o <- order(code, method = "radix", na.last = NA)
    n <- tabulate(code, length(cohs))
    if (any(n != 100)) stop("expected 100 ages for every cohort ", startbc, "-", endbc)
    o
  }
  rY <- cohort_rows(p_mortYSQ_AC[, 1, 1])
  mNS <- matrix(p_mortNS_AC[cohort_rows(p_mortNS_AC[, 1]), 5], 100, .nc)
  mCS <- matrix(p_mortCS_AC[cohort_rows(p_mortCS_AC[, 1]), 5], 100, .nc)
  # p_mortYSQ_AC[rows, 5, ] is (age x cohort) x years since quit; the kernel wants it transposed.
  list(survNS_ac = 1 - mNS, survCS_ac = 1 - mCS,
       survYSQ_jt = array(unname(t(1 - p_mortYSQ_AC[rY, 5, ])), c(40, 100, .nc)))
}

prepare_mort_ap <- function(m_p_mortNS_AP, m_p_mortCS_AP, a_p_mortYSQ_AP, df_census_data) {
  m_popdist <- as.matrix(df_census_data)
  colnames(m_popdist) <- as.character(startbc:endbc)
  stopifnot(dim(a_p_mortYSQ_AP)[3] == 40)
  # years since quit x age x year, for the kernel: a_p_mortYSQ_AP[, , j] - m_p_mortNS_AP
  list(popdist = m_popdist, dCS = m_p_mortCS_AP - m_p_mortNS_AP,
       dYSQ_jt = unname(aperm(a_p_mortYSQ_AP, c(3, 1, 2))) - rep(as.vector(m_p_mortNS_AP), each = 40))
}

# One sex's state inputs with the layouts the R recurrence (cohort_prevs(), sad_ap()) reads.
r_layouts <- function(g) {
  if (!is.null(g$mort$survYSQ_t)) return(g)
  g$mort$survNS_t <- t(g$mort$survNS_ac)
  g$mort$survCS_t <- t(g$mort$survCS_ac)
  g$mort$survYSQ_t <- matrix(aperm(g$mort$survYSQ_jt, c(3, 1, 2)), .nc * 40, 100)
  g$mort_ap$dYSQ <- aperm(g$mort_ap$dYSQ_jt, c(2, 3, 1))
  g
}

# data_dir: the packed model inputs file (data/model_inputs/state_inputs.rds, read with
# lib/model_inputs.R, which must be sourced) or a folder holding state_inputs/ with the .RData files.
get_state <- function(fipscode, data_dir) {
  key <- paste(data_dir, fipscode)
  if (identical(.cache$key, key)) return(.cache$state)

  s <- if (dir.exists(data_dir)) state_from_rdata(data_dir, fipscode) else state_from_packed(data_dir, fipscode)
  cc <- as.character(startbc:endbc)
  for (g in c("M", "F")) {  # the kernel's inputs: the birth cohorts, age x cohort
    s[[g]]$initAC_cc <- s[[g]]$initAC[, cc]
    s[[g]]$cessAC_cc <- s[[g]]$cessAC[, cc]
  }
  .cache$key <- key
  .cache$state <- s
  s
}

# get_state() from the .RData files in data_dir/state_inputs.
state_from_rdata <- function(data_dir, fipscode) {
  e <- new.env()
  load(file.path(data_dir, "state_inputs", "mort_rates", paste0("p.mort_", fipscode, ".RData")), envir = e)
  load(file.path(data_dir, "state_inputs", paste0("smk_", fipscode, ".RData")), envir = e)
  load(file.path(data_dir, "state_inputs", paste0("pop_", fipscode, ".RData")), envir = e)
  load(file.path(data_dir, "state_inputs", paste0("le_", fipscode, ".RData")), envir = e)
  list(
    M = list(initAC = e$m_M.initAC, cessAC = e$m_M.cessAC, NS.LE = e$m_M.NS.LE, census = e$df_M.census_data,
             mort = prepare_mortality(e$m_p_M.mortNS_AC, e$m_p_M.mortCS_AC, e$a_p_M.mortYSQ_AC),
             mort_ap = prepare_mort_ap(e$m_p_M.mortNS_AP, e$m_p_M.mortCS_AP, e$a_p_M.mortYSQ_AP, e$df_M.census_data)),
    F = list(initAC = e$m_F.initAC, cessAC = e$m_F.cessAC, NS.LE = e$m_F.NS.LE, census = e$df_F.census_data,
             mort = prepare_mortality(e$m_p_F.mortNS_AC, e$m_p_F.mortCS_AC, e$a_p_F.mortYSQ_AC),
             mort_ap = prepare_mort_ap(e$m_p_F.mortNS_AP, e$m_p_F.mortCS_AP, e$a_p_F.mortYSQ_AP, e$df_F.census_data)))
}

# get_state() from the packed model inputs (lib/model_inputs.R): the same values as reading the
# .RData-shaped objects (state_inputs_env()) through prepare_mortality(), whose long-form mortality
# is the age x cohort matrices cohort by cohort, without building that long form.
state_from_packed <- function(data_dir, fipscode) {
  if (exists("mi_ysq_shapes_cpp", envir = .kernel, inherits = FALSE)) return(state_from_packed_cpp(data_dir, fipscode))
  lapply(state_inputs_packed(data_dir, fipscode), function(d) {
    a <- d$mort_ac
    if (ncol(a$NS) != .nc || dim(a$YSQ)[3] != 40) stop("packed model inputs: unexpected grid")
    list(initAC = d$initAC, cessAC = d$cessAC, NS.LE = d$NS.LE, census = d$census,
         mort = list(survNS_ac = 1 - a$NS, survCS_ac = 1 - a$CS, survYSQ_jt = aperm(1 - a$YSQ, c(3, 1, 2))),
         mort_ap = prepare_mort_ap(d$NS_AP, d$CS_AP, d$YSQ_AP, d$census))
  })
}

# state_from_packed() with the former-smoker arrays built by the compiled kernel (identical values;
# the R version builds the full YSQ age x year array first, ~3x slower).
state_from_packed_cpp <- function(data_dir, fipscode) {
  D <- mi_state_arrays(data_dir, fipscode)
  dn <- read_model_inputs(data_dir)$dimnames
  lapply(D[c("M", "F")], function(d) {
    if (length(mi_ac_cols) != .nc || dim(d$YSQ)[3] != 40) stop("packed model inputs: unexpected grid")
    y <- .kernel$mi_ysq_shapes_cpp(d$YSQ, d$NS, mi_ac_cols, mi_ap_lin, mi_nA, mi_nG, mi_nysq)
    NS_AP <- mi_ap(d$NS)
    CS_AP <- mi_ap(d$CS)
    census <- mi_census(d, dn)
    m_popdist <- as.matrix(census)
    colnames(m_popdist) <- as.character(startbc:endbc)
    list(initAC = structure(d$init, dimnames = dn$initAC), cessAC = structure(d$cess, dimnames = dn$initAC),
         NS.LE = structure(d$LE, dimnames = dn$NS.LE), census = census,
         mort = list(survNS_ac = 1 - unname(mi_ac(d$NS)), survCS_ac = 1 - unname(mi_ac(d$CS)), survYSQ_jt = y$survYSQ_jt),
         mort_ap = list(popdist = m_popdist, dCS = CS_AP - NS_AP, dYSQ_jt = y$dYSQ_jt))
  })
}

# The state's no-policy baseline for one sex (g = "M" or "F"), run on first use and kept with the
# state: the full run for runstates(full = TRUE), and for full = FALSE the lean run (run_lean()),
# which with the compiled kernel also keeps the compartments the policy runs restart from.
state_base <- function(fipscode, data_dir, g, full) {
  s <- get_state(fipscode, data_dir)
  slot <- if (full) "base" else "base_lean"
  b <- s[[g]][[slot]]
  if (is.null(b)) {
    b <- if (full) run_cohorts(s[[g]]$initAC, s[[g]]$cessAC, s[[g]], full = TRUE) else run_lean(s[[g]], NULL, NULL)
    .cache$state[[g]][[slot]] <- b
  }
  b
}


#===============================================================================
# cohort life-course smoking transitions, output prevalence
#===============================================================================

# Prevalence and population by age and cohort -> the list returned by the original generate_prevs().
# full = FALSE leaves out m_NSprevAP, which only the full runstates() outputs read.
assemble_prevs <- function(m_NSprevAC, m_CSprevAC, m_popAC, a_FSprevAC, full = TRUE) {
  cc <- as.character(startbc:endbc)
  colnames(m_NSprevAC) <- colnames(m_CSprevAC) <- colnames(m_popAC) <- cc

  to_ap <- function(m) { out <- matrix(0, 100, .nc + 100); out[.ap_lin] <- m; out }
  m_popAP <- to_ap(m_popAC)
  m_CSprevAP <- to_ap(m_CSprevAC)
  m_NSprevAP <- if (full) to_ap(m_NSprevAC)
  a_FSprevAP <- NULL
  if (!is.null(a_FSprevAC)) {
    a_FSprevAP <- array(0, c(100, .nc + 100, 40))
    a_FSprevAP[.ap_lin3] <- a_FSprevAC
    colnames(a_FSprevAP) <- as.character(startbc:endyear)
  }
  m_smokersAP <- m_CSprevAP * m_popAP
  colnames(m_popAP) <- colnames(m_CSprevAP) <- as.character(startbc:endyear)
  if (full) colnames(m_NSprevAP) <- as.character(startbc:endyear)

  list(m_output = NULL, m_NSprevAC = m_NSprevAC, m_CSprevAC = m_CSprevAC,
       a_FSprevAC = a_FSprevAC, m_popAC = m_popAC, m_NSprevAP = m_NSprevAP,
       m_CSprevAP = m_CSprevAP, a_FSprevAP = a_FSprevAP, m_popAP = m_popAP, m_smokersAP = m_smokersAP)
}

cohort_prevs <- function(m_init_AC, m_cess_AC, mort) {
  cc <- as.character(startbc:endbc)
  ip <- t(m_init_AC[, cc]); cp <- t(m_cess_AC[, cc])
  sNS <- mort$survNS_t; sCS <- mort$survCS_t; sY <- mort$survYSQ_t

  NS <- CS <- matrix(0, .nc, 100)
  Fm <- matrix(0, .nc * 40, 100)
  NS[, 1] <- v_stdbirths[1:.nc]
  for (i in 2:100) {
    ns <- NS[, i-1]; cs <- CS[, i-1]; p_i <- ip[, i-1]; p_c <- cp[, i-1]
    s_ns <- sNS[, i-1]; s_cs <- sCS[, i-1]; f <- Fm[, i-1]; s_y <- sY[, i-1]
    NS[, i] <- ns * (1 - p_i) * s_ns
    CS[, i] <- ns * p_i * s_ns + cs * (1 - p_c) * s_cs
    Fm[, i] <- c(cs * (p_c) * s_cs,
                 f[.fs_shift] * s_y[.fs_shift],
                 f[.fs_39] * s_y[.fs_39] + f[.fs_40] * s_y[.fs_40])
  }
  NS <- t(NS); CS <- t(CS)
  FS <- aperm(array(Fm, c(.nc, 40, 100)), c(3, 1, 2))
  m_popAC <- NS + CS + rowSums(FS, dims = 2)
  assemble_prevs(NS / m_popAC, CS / m_popAC, m_popAC, FS / as.vector(m_popAC))
}


#===============================================================================
# Smoking-attributable deaths (SADs) and years of life lost (YLL)
#===============================================================================

# The original AP-to-AC loop assigns m_AC[i, j - i + 1] for every j, so for j < i - 1 the column
# index is negative and fills every other column of row i. The cells it never assigns afterwards
# (row i >= 3, columns past 193 - i + 1) therefore hold m_AP[i, i - 2]; reproduced here exactly.
ap_to_ac <- function(m_AP) {
  m_AC <- matrix(NA_real_, 100, .nc)
  m_AC[.ac_ok_dst] <- m_AP[.ac_ok_src]
  m_AC[.ac_tail_dst] <- m_AP[.ac_tail_src]
  m_AC
}

sad_ap <- function(l_prev_outputs, mort_ap) {
  m_popdist <- mort_ap$popdist
  m_SAD_AP <- m_popdist * (l_prev_outputs$m_CSprevAP[, v_calyears] * mort_ap$dCS)
  for (j in 1:40) {
    m_SAD_AP <- m_SAD_AP + m_popdist * l_prev_outputs$a_FSprevAP[, v_calyears, j] * mort_ap$dYSQ[, , j]
  }
  m_SAD_AP
}

# full = FALSE returns df_SAD_AP and df_YLL_AP as NULL; the vectors and AC matrices are unchanged.
mort_outcomes <- function(m_SAD_AP, m_NS.LE, full = TRUE) {
  if (full) {
    df_SAD_AP <- as.data.frame(m_SAD_AP)
    v_SADyear <- colSums(df_SAD_AP)
    df_YLL_AP <- df_SAD_AP * m_NS.LE
    v_YLLyear <- colSums(df_YLL_AP)
    m_SAD_AP <- as.matrix(df_SAD_AP)
    m_YLL_AP <- as.matrix(df_YLL_AP)
  } else {
    df_SAD_AP <- df_YLL_AP <- NULL
    v_SADyear <- colSums(m_SAD_AP)
    m_YLL_AP <- m_SAD_AP * m_NS.LE
    v_YLLyear <- colSums(m_YLL_AP)
  }

  m_SAD_AC <- ap_to_ac(m_SAD_AP)
  m_YLL_AC <- ap_to_ac(m_YLL_AP)
  colnames(m_SAD_AC) <- colnames(m_YLL_AC) <- as.character(startbc:endbc)
  rownames(m_SAD_AC) <- rownames(m_YLL_AC) <- 0:99

  list(df_SAD_AP = df_SAD_AP, v_SADyear = v_SADyear,
       df_YLL_AP = df_YLL_AP, v_YLLyear = v_YLLyear,
       m_SAD_AC = m_SAD_AC, m_YLL_AC = m_YLL_AC,
       m_SADgrp = grp_colsums(m_SAD_AP), m_YLLgrp = grp_colsums(m_YLL_AP))
}

# Cohort model plus mortality outcomes for one sex. g holds that sex's cached state inputs.
# full = FALSE leaves out the former-smoker prevalence arrays, which only feed the SAD sum, and the
# data-frame copies of SAD and YLL.
run_cohorts <- function(m_init_AC, m_cess_AC, g, full = TRUE) {
  if (use_kernel()) {
    cc <- as.character(startbc:endbc)
    k <- .kernel$cohort_kernel(m_init_AC[, cc], m_cess_AC[, cc], g$mort$survNS_ac, g$mort$survCS_ac,
                               g$mort$survYSQ_jt, v_stdbirths[1:.nc], g$mort_ap$popdist,
                               g$mort_ap$dCS, g$mort_ap$dYSQ_jt, full)
    prev <- assemble_prevs(k$NSprev, k$CSprev, k$pop, k$FSprev, full)
    m_SAD_AP <- k$SAD
    dimnames(m_SAD_AP) <- dimnames(g$mort_ap$popdist)
  } else {
    g <- r_layouts(g)
    prev <- cohort_prevs(m_init_AC, m_cess_AC, g$mort)
    m_SAD_AP <- sad_ap(prev, g$mort_ap)
    if (!full) prev["a_FSprevAC"] <- prev["a_FSprevAP"] <- list(NULL)
  }
  list(prev = prev, mort = mort_outcomes(m_SAD_AP, g$NS.LE, full))
}

# A state's age x cohort input under a policy effect (age x calendar year), as the original
# multiplies them cell by cell.
policy_AC <- function(m_AC, effect) {
  m <- matrix(m_AC[.ac_lin] * effect[.ap_lin], 100, .nc)
  colnames(m) <- as.character(startbc:endbc)
  m
}

# The cohort model and mortality outcomes for one sex, keeping only what the TCP tool tables read:
# prev holds m_popAP and m_smokersAP, mort the vectors and AC matrices of mort_outcomes(full = FALSE).
# effI, effC: the policy effects, or NULL for the baseline. With the compiled kernel, `base` is the
# baseline's own run_lean() result: its kept compartments let the kernel skip the calendar years
# before the policy takes effect, which are the baseline's (see tcp_kernel()).
run_lean <- function(g, effI, effC, base = NULL) {
  if (!use_kernel() || (is.null(base$kernel) && !is.null(effI))) {
    init <- if (is.null(effI)) g$initAC else policy_AC(g$initAC, effI)
    cess <- if (is.null(effC)) g$cessAC else policy_AC(g$cessAC, effC)
    r <- run_cohorts(init, cess, g, full = FALSE)
    r$prev <- r$prev[c("m_popAP", "m_smokersAP")]
    return(r)
  }
  if (!is.null(effI)) {
    if (!is.double(effI)) storage.mode(effI) <- "double"
    if (!is.double(effC)) storage.mode(effC) <- "double"
  }
  k <- .kernel$tcp_kernel(g$initAC_cc, g$cessAC_cc, effI, effC, g$mort$survNS_ac, g$mort$survCS_ac,
                          g$mort$survYSQ_jt, v_stdbirths[1:.nc], g$mort_ap$popdist,
                          g$mort_ap$dCS, g$mort_ap$dYSQ_jt, g$NS.LE, base$kernel, NULL)
  m_popAP <- k$popAP
  colnames(m_popAP) <- .ap_years
  v_SADyear <- k$vSAD; v_YLLyear <- k$vYLL
  names(v_SADyear) <- names(v_YLLyear) <- colnames(g$mort_ap$popdist)
  m_SAD_AC <- k$SAD_AC; m_YLL_AC <- k$YLL_AC
  dimnames(m_SAD_AC) <- dimnames(m_YLL_AC) <- .ac_dimnames
  m_SAD_AP <- k$SAD
  dimnames(m_SAD_AP) <- dimnames(g$mort_ap$popdist)
  out <- list(prev = list(m_popAP = m_popAP, m_smokersAP = k$smkAP),
              mort = list(df_SAD_AP = NULL, v_SADyear = v_SADyear, df_YLL_AP = NULL, v_YLLyear = v_YLLyear,
                          m_SAD_AC = m_SAD_AC, m_YLL_AC = m_YLL_AC,
                          m_SADgrp = grp_colsums(m_SAD_AP),
                          m_YLLgrp = grp_colsums(m_SAD_AP * g$NS.LE[, seq_len(ncol(m_SAD_AP)), drop = FALSE])))
  if (is.null(effI)) out$kernel <- k[c("popAP", "smkAP", "SAD", "NS", "CS", "F")]
  out
}


#===============================================================================
# Run one state under one set of policy effects
#===============================================================================

# full = FALSE returns df_mort.outputs and df_CSprevs.by.state as NULL, and prevalence objects
# (policy and baseline) holding only m_popAP and m_smokersAP; the TCP tool outputs
# (generate_TCPoutput, tcp_tables) are unchanged.
runstates <- function(fipscode, m.initiation.effect, m.cessation.effect, data_dir = "data",
                      full = TRUE) {
  s <- get_state(fipscode, data_dir)

  if (full) {
    male <- run_cohorts(policy_AC(s$M$initAC, m.initiation.effect),
                        policy_AC(s$M$cessAC, m.cessation.effect), s$M, full)
    female <- run_cohorts(policy_AC(s$F$initAC, m.initiation.effect),
                          policy_AC(s$F$cessAC, m.cessation.effect), s$F, full)
  }
  base_M <- state_base(fipscode, data_dir, "M", full)
  base_F <- state_base(fipscode, data_dir, "F", full)
  if (!full) {
    male <- run_lean(s$M, m.initiation.effect, m.cessation.effect, base_M)
    female <- run_lean(s$F, m.initiation.effect, m.cessation.effect, base_F)
  }
  l_M.policy.prev <- male$prev; l_M.policy.mort <- male$mort
  l_F.policy.prev <- female$prev; l_F.policy.mort <- female$mort
  l_M.base.prev <- base_M$prev; l_F.base.prev <- base_F$prev
  l_M.base.mort <- base_M$mort; l_F.base.mort <- base_F$mort
  df_M.census_data <- s$M$census; df_F.census_data <- s$F$census

  l_prev_out <- list(
    state = fipscode,
    m_M_smokers = l_M.policy.prev$m_smokersAP,
    m_F_smokers = l_F.policy.prev$m_smokersAP,
    m_M_popAP = l_M.policy.prev$m_popAP,
    m_F_popAP = l_F.policy.prev$m_popAP,
    male_prev_obj        = l_M.policy.prev,
    female_prev_obj      = l_F.policy.prev,
    male_base_prev_obj   = l_M.base.prev,
    female_base_prev_obj = l_F.base.prev,
    male_mort_obj        = l_M.policy.mort,
    female_mort_obj      = l_F.policy.mort,
    male_base_mort_obj   = l_M.base.mort,
    female_base_mort_obj = l_F.base.mort,
    startbc   = startbc,
    endbc     = endbc,
    endyear   = endyear
  )
  if (!full) {
    return(list(df_mort.outputs = NULL, l_prev_out = l_prev_out, df_CSprevs.by.state = NULL))
  }

  #------------------- format prev for outputting -----------------------------------
  df_CSprevs.by.state <- NULL
  v_minage <- c(18, 18, 25, 45, 65)
  v_maxage <- c(99, 24, 44, 64, 99)
  m_M.CSprev <- l_M.policy.prev$m_CSprevAP
  m_F.CSprev <- l_F.policy.prev$m_CSprevAP
  m.M.pop_AP <- as.matrix(cbind(df_M.census_data, rep(df_M.census_data[cohyears], 100)))
  m.F.pop_AP <- as.matrix(cbind(df_F.census_data, rep(df_F.census_data[cohyears], 100)))
  colnames(m.M.pop_AP) <- colnames(m.F.pop_AP) <- as.character(startbc:endyear)

  for (i in 1:5) {
    rows <- (v_minage[i] + 1):(v_maxage[i] + 1)
    v_M.num <- colSums(m.M.pop_AP[rows, ] * m_M.CSprev[rows, ])
    v_F.num <- colSums(m.F.pop_AP[rows, ] * m_F.CSprev[rows, ])
    v_M.den <- colSums(m.M.pop_AP[rows, ])
    v_F.den <- colSums(m.F.pop_AP[rows, ])
    v_M.prev.minmax <- v_M.num / v_M.den
    v_F.prev.minmax <- v_F.num / v_F.den
    v_B.prev.minmax <- (v_M.num + v_F.num) / (v_M.den + v_F.den)

    df_CSprevbystate_temp <- as.data.frame(rbind(
      cbind(v_M.prev.minmax[1:cohyears], "Men"),
      cbind(v_F.prev.minmax[1:cohyears], "Women"),
      cbind(v_B.prev.minmax[1:cohyears], "Both")
    ))
    colnames(df_CSprevbystate_temp) <- c("prev", "gender")
    df_CSprevbystate_temp$age <- paste0(v_minage[i], ".", v_maxage[i])
    df_CSprevbystate_temp$year <- rep(names(v_M.prev.minmax[1:cohyears]), 3)
    df_CSprevbystate_temp$state <- fipscode
    df_CSprevbystate_temp$abbr <- fips_to_abbr(fipscode)
    df_CSprevs.by.state <- rbind(df_CSprevs.by.state, df_CSprevbystate_temp)
  }
  df_CSprevs.by.state$prev <- as.numeric(df_CSprevs.by.state$prev)
  df_CSprevs.by.state$year <- as.numeric(df_CSprevs.by.state$year)

  #---------------format policy YLL and SADs for outputting --------------------
  v_M.YLLyear <- l_M.policy.mort$v_YLLyear
  v_F.YLLyear <- l_F.policy.mort$v_YLLyear
  v_B.YLLyear <- v_M.YLLyear + v_F.YLLyear
  v_M.SADyear <- l_M.policy.mort$v_SADyear
  v_F.SADyear <- l_F.policy.mort$v_SADyear
  v_B.SADyear <- v_M.SADyear + v_F.SADyear

  v_M.LYGyear <- colSums(l_M.base.mort$df_YLL_AP - l_M.policy.mort$df_YLL_AP)
  v_F.LYGyear <- colSums(l_F.base.mort$df_YLL_AP - l_F.policy.mort$df_YLL_AP)
  v_B.LYGyear <- v_M.LYGyear + v_F.LYGyear

  v_M.SADs_averted_year <- l_M.base.mort$v_SADyear - l_M.policy.mort$v_SADyear
  v_F.SADs_averted_year <- l_F.base.mort$v_SADyear - l_F.policy.mort$v_SADyear
  v_B.SADs_averted_year <- v_M.SADs_averted_year + v_F.SADs_averted_year

  mortout <- function(YLL, SAD, LYG, SADav, label) {
    cbind(YLL, cumsum(YLL), SAD, cumsum(SAD), LYG, cumsum(LYG), SADav, cumsum(SADav), startbc:endbc, label)
  }
  df_mort.outputs <- as.data.frame(rbind(
    mortout(v_M.YLLyear, v_M.SADyear, v_M.LYGyear, v_M.SADs_averted_year, "Male"),
    mortout(v_F.YLLyear, v_F.SADyear, v_F.LYGyear, v_F.SADs_averted_year, "Female"),
    mortout(v_B.YLLyear, v_B.SADyear, v_B.LYGyear, v_B.SADs_averted_year, "Both")))
  colnames(df_mort.outputs) <- c("YLL", "YLLcum", "SADs", "SADcum", "LYG", "LYGcum",
                                 "SADsAverted", "SADsAvertedcum", "year", "gender")
  df_mort.outputs$state <- fipscode
  df_mort.outputs$abbr <- fips_to_abbr(fipscode)
  num_cols <- c("YLL", "YLLcum", "SADs", "SADcum", "LYG", "LYGcum", "SADsAverted", "SADsAvertedcum", "year")
  df_mort.outputs[num_cols] <- lapply(df_mort.outputs[num_cols], as.numeric)

  list(df_mort.outputs = df_mort.outputs,
       l_prev_out = l_prev_out,
       df_CSprevs.by.state = df_CSprevs.by.state)
}


#===============================================================================
# TCP Tool output tables
#===============================================================================

tcp_results <- function(l_prev_out, policyyear, coh_keep) {
  mb <- l_prev_out$male_base_prev_obj; fb <- l_prev_out$female_base_prev_obj
  mp <- l_prev_out$male_prev_obj;      fp <- l_prev_out$female_prev_obj
  yrs <- policyyear:l_prev_out$endyear
  col_of <- match(as.character(yrs), colnames(mb$m_popAP))
  if (anyNA(col_of)) stop("Year ", yrs[is.na(col_of)][1], " not found in AP matrices.")

  cohs <- as.integer(coh_keep)
  year <- rep(yrs, each = length(cohs))
  cohort <- rep(cohs, times = length(yrs))
  age <- year - cohort
  keep <- age >= 0 & age <= 99
  year <- year[keep]; cohort <- cohort[keep]; age <- age[keep]
  ix <- cbind(age + 1, col_of[match(year, yrs)])
  df_cohort <- data.frame(
    year = year, age = as.character(age), cohort = as.character(cohort),
    males_baseline = mb$m_smokersAP[ix] / mb$m_popAP[ix],
    females_baseline = fb$m_smokersAP[ix] / fb$m_popAP[ix],
    males_policy = mp$m_smokersAP[ix] / mp$m_popAP[ix],
    females_policy = fp$m_smokersAP[ix] / fp$m_popAP[ix],
    both_baseline = (mb$m_smokersAP[ix] + fb$m_smokersAP[ix]) / (mb$m_popAP[ix] + fb$m_popAP[ix]),
    both_policy = (mp$m_smokersAP[ix] + fp$m_smokersAP[ix]) / (mp$m_popAP[ix] + fp$m_popAP[ix]),
    policy_year = policyyear,
    stringsAsFactors = FALSE)

  agegroups <- c("12-17", "18-24", "25-44", "45-64", "65p", "18-99")
  agel <- c(12, 18, 25, 45, 65, 18)
  ageu <- c(17, 24, 44, 64, 99, 99)
  safe_rate <- function(n, d) ifelse(d > 0, n / d, 0)
  cs <- function(m, rows) colSums(m[rows, col_of, drop = FALSE])
  df_groups <- do.call(rbind, lapply(seq_along(agegroups), function(kag) {
    rows <- (agel[kag]:ageu[kag]) + 1
    Ms_b <- cs(mb$m_smokersAP, rows); Mp_b <- cs(mb$m_popAP, rows)
    Fs_b <- cs(fb$m_smokersAP, rows); Fp_b <- cs(fb$m_popAP, rows)
    Ms_p <- cs(mp$m_smokersAP, rows); Mp_p <- cs(mp$m_popAP, rows)
    Fs_p <- cs(fp$m_smokersAP, rows); Fp_p <- cs(fp$m_popAP, rows)
    data.frame(year = yrs, age = agegroups[kag], cohort = "ALL",
               males_baseline = safe_rate(Ms_b, Mp_b), females_baseline = safe_rate(Fs_b, Fp_b),
               males_policy = safe_rate(Ms_p, Mp_p), females_policy = safe_rate(Fs_p, Fp_p),
               both_baseline = safe_rate(Ms_b + Fs_b, Mp_b + Fp_b),
               both_policy = safe_rate(Ms_p + Fs_p, Mp_p + Fp_p),
               policy_year = policyyear, stringsAsFactors = FALSE)
  }))
  df_groups <- df_groups[order(match(df_groups$year, yrs), match(df_groups$age, agegroups)), ]

  out <- rbind(df_cohort, df_groups)
  rownames(out) <- NULL
  out[order(out$cohort, out$age, out$year), ]
}

generate_TCPoutput <- function(l_prev_out, fipscode, policyyear,
                               s_cohorts = seq(1970, 2030, by = 10),
                               out_root = "tcp_tool",
                               policy_name = NULL,
                               scenario_tag = "scenario",
                               write_files = TRUE) {
  if (is.null(policy_name) || !nzchar(policy_name)) {
    return(invisible(NULL))
  }
  abbr <- fips_to_abbr(fipscode)

  coh_keep <- as.character(s_cohorts)
  coh_keep <- coh_keep[coh_keep %in% colnames(l_prev_out$male_base_mort_obj$m_SAD_AC)]
  if (length(coh_keep) == 0) stop("None of s_cohorts exist in the AC matrices.")

  cum_by_age <- function(m_base_AC, m_pol_AC) {
    m_diff <- m_base_AC[, coh_keep, drop = FALSE] - m_pol_AC[, coh_keep, drop = FALSE]
    m_diff[is.na(m_diff)] <- 0
    apply(m_diff, 2, cumsum)
  }
  make_cohort_long <- function(M_mat, F_mat, value_M, value_F) {
    age <- rep(0:99, times = length(coh_keep))
    cohort <- rep(coh_keep, each = 100)
    out <- data.frame(year = as.integer(cohort) + age, age = as.character(age), cohort = cohort,
                      stringsAsFactors = FALSE)
    out[[value_M]] <- as.numeric(M_mat)
    out[[value_F]] <- as.numeric(F_mat)
    out[out$year >= policyyear, , drop = FALSE]
  }
  # ALL rows by age group (age at death): one block of years per group
  make_all <- function(m_base_M, m_pol_M, m_base_F, m_pol_F, col_M, col_F) {
    yrs <- as.integer(rownames(m_base_M))
    if (length(yrs) == 0) stop("Age-group sums must have row names equal to calendar years.")
    ord <- order(yrs)
    do.call(rbind, lapply(seq_along(tcp_agegroups), function(k) {
      df <- data.frame(year = yrs[ord], age = tcp_agegroups[k], cohort = "ALL", stringsAsFactors = FALSE)
      df[[col_M]] <- cumsum(m_base_M[ord, k] - m_pol_M[ord, k])
      df[[col_F]] <- cumsum(m_base_F[ord, k] - m_pol_F[ord, k])
      df[df$year >= policyyear, , drop = FALSE]
    }))
  }

  p <- l_prev_out
  deathsfile <- rbind(
    make_cohort_long(cum_by_age(p$male_base_mort_obj$m_SAD_AC, p$male_mort_obj$m_SAD_AC),
                     cum_by_age(p$female_base_mort_obj$m_SAD_AC, p$female_mort_obj$m_SAD_AC),
                     "deaths_avoided_males", "deaths_avoided_females"),
    make_all(p$male_base_mort_obj$m_SADgrp, p$male_mort_obj$m_SADgrp,
             p$female_base_mort_obj$m_SADgrp, p$female_mort_obj$m_SADgrp,
             "deaths_avoided_males", "deaths_avoided_females"))
  lygfile <- rbind(
    make_cohort_long(cum_by_age(p$male_base_mort_obj$m_YLL_AC, p$male_mort_obj$m_YLL_AC),
                     cum_by_age(p$female_base_mort_obj$m_YLL_AC, p$female_mort_obj$m_YLL_AC),
                     "cLYG_males", "cLYG_females"),
    make_all(p$male_base_mort_obj$m_YLLgrp, p$male_mort_obj$m_YLLgrp,
             p$female_base_mort_obj$m_YLLgrp, p$female_mort_obj$m_YLLgrp,
             "cLYG_males", "cLYG_females"))
  deathsfile$policy_year <- policyyear
  lygfile$policy_year <- policyyear
  resultsfile <- tcp_results(l_prev_out, policyyear, coh_keep)

  if (write_files) {
    policy_part <- if (!is.null(policy_name) && nzchar(policy_name)) policy_name else NULL
    dirs <- lapply(c("deaths", "lyg", "results"), function(d) do.call(file.path, as.list(c(out_root, abbr, policy_part, d))))
    for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(deathsfile,  file.path(dirs[[1]], paste0("deaths_",  scenario_tag, ".csv")))
    readr::write_csv(lygfile,     file.path(dirs[[2]], paste0("lyg_",     scenario_tag, ".csv")))
    readr::write_csv(resultsfile, file.path(dirs[[3]], paste0("results_", scenario_tag, ".csv")))
  }
  invisible(list(deaths = deathsfile, lyg = lygfile, results = resultsfile))
}


# The tables generate_TCPoutput(write_files = FALSE) returns, for many scenarios of one state.
# Everything that is the same for every scenario of the state (row layout and order, the baseline
# columns and baseline sums) is computed on the first call for each policy year and kept in
# `memo`, an environment the caller keeps per state; later calls compute only the policy values.
# Returns, for deaths, lyg and results, list(labels = <data frame of the non-value columns>,
# values = <numeric matrix of the value columns>); tcp_table_df() joins them into the data frame
# generate_TCPoutput() returns.
tcp_tables <- function(l_prev_out, policyyear, memo, s_cohorts = seq(1970, 2030, by = 10)) {
  p <- l_prev_out
  m <- tcp_memo(p, policyyear, memo, s_cohorts)
  tcp_values(m, tcp_extract(p$male_prev_obj, p$male_mort_obj, m),
             tcp_extract(p$female_prev_obj, p$female_mort_obj, m))
}

# tcp_tables() for one scenario of a state, run from its policy effects: the same tables as
# tcp_tables(runstates(..., full = FALSE)$l_prev_out, ...). With the compiled kernel, the kernel
# returns only the values the tables read (tcp_kernel(keep = ...)) instead of the full objects.
tcp_tables_scenario <- function(fipscode, m.initiation.effect, m.cessation.effect, policyyear, memo,
                                data_dir = "data", s_cohorts = seq(1970, 2030, by = 10)) {
  base_M <- state_base(fipscode, data_dir, "M", FALSE)
  base_F <- state_base(fipscode, data_dir, "F", FALSE)
  if (!use_kernel() || is.null(base_M$kernel) || is.null(base_F$kernel)) {
    out <- runstates(fipscode, m.initiation.effect, m.cessation.effect, data_dir = data_dir, full = FALSE)
    return(tcp_tables(out$l_prev_out, policyyear, memo, s_cohorts))
  }
  s <- get_state(fipscode, data_dir)
  m <- tcp_memo(list(male_base_prev_obj = base_M$prev, female_base_prev_obj = base_F$prev,
                     male_base_mort_obj = base_M$mort, female_base_mort_obj = base_F$mort, endyear = endyear),
                policyyear, memo, s_cohorts)
  if (!is.double(m.initiation.effect)) storage.mode(m.initiation.effect) <- "double"
  if (!is.double(m.cessation.effect)) storage.mode(m.cessation.effect) <- "double"
  kernel_extract <- function(g, base) {
    k <- .kernel$tcp_kernel(g$initAC_cc, g$cessAC_cc, m.initiation.effect, m.cessation.effect,
                            g$mort$survNS_ac, g$mort$survCS_ac, g$mort$survYSQ_jt, v_stdbirths[1:.nc],
                            g$mort_ap$popdist, g$mort_ap$dCS, g$mort_ap$dYSQ_jt, g$NS.LE, base$kernel, m$keep)
    list(SAD_AC = k$SAD_AC, YLL_AC = k$YLL_AC, v_SADyear = k$vSAD, v_YLLyear = k$vYLL,
         smk = k$smk, pop = k$pop, smk_grp = as.vector(k$smk_grp), pop_grp = as.vector(k$pop_grp),
         SADgrp = k$sad_grp, YLLgrp = k$yll_grp)
  }
  tcp_values(m, kernel_extract(s$M, base_M), kernel_extract(s$F, base_F))
}

# The layout memo for one policy year (tcp_layout()), computed on first use.
tcp_memo <- function(p, policyyear, memo, s_cohorts) {
  key <- as.character(policyyear)
  m <- memo[[key]]
  if (is.null(m)) {
    m <- tcp_layout(p, policyyear, s_cohorts)
    assign(key, m, envir = memo)
  }
  m
}

# What tcp_values() reads from one sex's policy prevalence and mortality objects. smk_grp and
# pop_grp are the age groups' yearly sums, one group after another.
tcp_extract <- function(prev, mort, m) {
  cs <- function(x, rows) colSums(x[rows, m$col_of, drop = FALSE])
  list(SAD_AC = mort$m_SAD_AC[, m$coh_keep, drop = FALSE], YLL_AC = mort$m_YLL_AC[, m$coh_keep, drop = FALSE],
       v_SADyear = mort$v_SADyear, v_YLLyear = mort$v_YLLyear,
       SADgrp = unname(mort$m_SADgrp), YLLgrp = unname(mort$m_YLLgrp),
       smk = prev$m_smokersAP[m$cell], pop = prev$m_popAP[m$cell],
       smk_grp = unlist(lapply(m$group_rows, function(rows) cs(prev$m_smokersAP, rows))),
       pop_grp = unlist(lapply(m$group_rows, function(rows) cs(prev$m_popAP, rows))))
}

# The policy values of tcp_tables() from the male (M) and female (F) tcp_extract() values.
tcp_values <- function(m, M, F) {
  # deaths and lyg: cumulative baseline - policy by age within each kept cohort, then by year
  cum_long <- function(b_AC, p_AC) {
    d <- b_AC - p_AC
    d[is.na(d)] <- 0
    for (j in seq_len(ncol(d))) d[, j] <- cumsum(d[, j])
    as.numeric(d)[m$long_keep]
  }
  cum_all <- function(b_v, p_v) cumsum(b_v - as.numeric(p_v)[m$all_ord])[m$all_keep]
  # by age group (age at death), one block of years per group, in tcp_agegroups order
  cum_grp <- function(b_m, p_m) unlist(lapply(seq_len(ncol(b_m)), function(k) cum_all(b_m[, k], p_m[, k])))
  mort_values <- function(what, cols) {
    v <- cbind(c(cum_long(m$base[[paste0("M_", what, "_AC")]], M[[paste0(what, "_AC")]]),
                 cum_grp(m$base[[paste0("M_", what, "grp")]], M[[paste0(what, "grp")]])),
               c(cum_long(m$base[[paste0("F_", what, "_AC")]], F[[paste0(what, "_AC")]]),
                 cum_grp(m$base[[paste0("F_", what, "grp")]], F[[paste0(what, "grp")]])))
    colnames(v) <- cols
    v
  }

  # results: policy prevalence for the cohort rows and the age-group rows
  Ms <- M$smk; Mp <- M$pop
  Fs <- F$smk; Fp <- F$pop
  # The values of ifelse(d > 0, n / d, 0), without its names (the table's row names are the
  # baseline's, below).
  safe_rate <- function(n, d) {
    r <- n / d
    ok <- d > 0
    r[which(!ok)] <- 0
    r[which(is.na(ok))] <- NA
    r
  }
  # A policy column: the cohort cells, then the age groups (one after another, as tcp_layout()
  # binds them), in the table's row order.
  pol <- function(cells, groups) c(cells, groups[m$group_ord])[m$results_ord]
  Ms_p <- M$smk_grp; Mp_p <- M$pop_grp
  Fs_p <- F$smk_grp; Fp_p <- F$pop_grp
  # As cbind(<baseline columns>, <policy columns>): the row names are the baseline columns' names.
  b <- m$base$results
  stopifnot(!is.null(rownames(b)))
  n <- nrow(b)
  bv <- as.vector(b)
  res <- matrix(c(bv[1:n], bv[n + 1:n], pol(Ms / Mp, safe_rate(Ms_p, Mp_p)), pol(Fs / Fp, safe_rate(Fs_p, Fp_p)),
                  bv[2 * n + 1:n], pol((Ms + Fs) / (Mp + Fp), safe_rate(Ms_p + Fs_p, Mp_p + Fp_p))), n, 6)
  dimnames(res) <- list(rownames(b), c("males_baseline", "females_baseline", "males_policy", "females_policy",
                                       "both_baseline", "both_policy"))

  list(deaths = list(labels = m$labels$deaths, values = mort_values("SAD", c("deaths_avoided_males", "deaths_avoided_females"))),
       lyg = list(labels = m$labels$lyg, values = mort_values("YLL", c("cLYG_males", "cLYG_females"))),
       results = list(labels = m$labels$results, values = res))
}

# The scenario-independent part of tcp_tables() for one state and policy year: the row layout
# (tcp_rows(), the same for every state) and the state's baseline values in it.
tcp_layout <- function(p, policyyear, s_cohorts) {
  r <- tcp_rows(p, policyyear, s_cohorts)
  base <- list()
  for (g in c("M", "F")) {
    b <- p[[if (g == "M") "male_base_mort_obj" else "female_base_mort_obj"]]
    for (what in c("SAD", "YLL")) {
      base[[paste0(g, "_", what, "_AC")]] <- b[[paste0("m_", what, "_AC")]][, r$coh_keep, drop = FALSE]
      base[[paste0(g, "_", what, "year")]] <- as.numeric(b[[paste0("v_", what, "year")]])[r$all_ord]
      base[[paste0(g, "_", what, "grp")]] <- unname(b[[paste0("m_", what, "grp")]])[r$all_ord, , drop = FALSE]
    }
  }

  # results: baseline prevalence for the (year, cohort) cells, then the age groups by year
  mb <- p$male_base_prev_obj; fb <- p$female_base_prev_obj
  Ms <- mb$m_smokersAP[r$cell]; Mp <- mb$m_popAP[r$cell]
  Fs <- fb$m_smokersAP[r$cell]; Fp <- fb$m_popAP[r$cell]
  safe_rate <- function(n, d) ifelse(d > 0, n / d, 0)
  cs <- function(x, rows) colSums(x[rows, r$col_of, drop = FALSE])
  grp <- lapply(r$group_rows, function(rows) {
    Ms_b <- cs(mb$m_smokersAP, rows); Mp_b <- cs(mb$m_popAP, rows)
    Fs_b <- cs(fb$m_smokersAP, rows); Fp_b <- cs(fb$m_popAP, rows)
    cbind(safe_rate(Ms_b, Mp_b), safe_rate(Fs_b, Fp_b), safe_rate(Ms_b + Fs_b, Mp_b + Fp_b))
  })
  base$results <- rbind(cbind(Ms / Mp, Fs / Fp, (Ms + Fs) / (Mp + Fp)),
                        do.call(rbind, grp)[r$group_ord, , drop = FALSE])[r$results_ord, , drop = FALSE]
  c(r[c("coh_keep", "long_keep", "all_ord", "all_keep", "col_of", "cell", "group_rows", "group_ord",
        "results_ord", "keep", "labels")], list(base = base))
}

# The rows of tcp_tables() for one policy year: which cells and years each table reads, their order
# and labels. They depend only on the policy year, the cohorts and the shape of the model's objects
# (the same for every state), so they are computed once per process and policy year.
.tcp_rows_memo <- new.env()
tcp_rows <- function(p, policyyear, s_cohorts) {
  shape <- list(policyyear, s_cohorts, p$endyear, colnames(p$male_base_mort_obj$m_SAD_AC),
                names(p$male_base_mort_obj$v_SADyear), colnames(p$male_base_prev_obj$m_popAP),
                nrow(p$male_base_prev_obj$m_popAP))
  key <- as.character(policyyear)
  hit <- .tcp_rows_memo[[key]]
  if (!is.null(hit) && identical(hit$shape, shape)) return(hit$rows)

  coh_keep <- as.character(s_cohorts)
  coh_keep <- coh_keep[coh_keep %in% colnames(p$male_base_mort_obj$m_SAD_AC)]
  if (length(coh_keep) == 0) stop("None of s_cohorts exist in the AC matrices.")

  # deaths / lyg rows: each kept cohort by age from the policy year, then ALL by year
  long_year <- as.integer(rep(coh_keep, each = 100)) + rep(0:99, times = length(coh_keep))
  long_keep <- long_year >= policyyear
  all_years <- as.integer(names(p$male_base_mort_obj$v_SADyear))
  all_ord <- order(all_years)
  all_keep <- all_years[all_ord] >= policyyear
  # age: the cohort's age that year for cohort rows; the age group (age at death) for ALL rows,
  # one block of years per group
  long_age <- rep(0:99, times = length(coh_keep))
  ng <- length(tcp_agegroups)
  mort_labels <- data.frame(year = c(long_year[long_keep], rep(all_years[all_ord][all_keep], ng)),
                            age = c(as.character(long_age[long_keep]), rep(tcp_agegroups, each = sum(all_keep))),
                            cohort = c(rep(coh_keep, each = 100)[long_keep], rep("ALL", ng * sum(all_keep))),
                            policy_year = policyyear, stringsAsFactors = FALSE)

  # results rows: (year, cohort) cells, then age groups by year, sorted as tcp_results() sorts
  mb <- p$male_base_prev_obj
  yrs <- policyyear:p$endyear
  col_of <- match(as.character(yrs), colnames(mb$m_popAP))
  if (anyNA(col_of)) stop("Year ", yrs[is.na(col_of)][1], " not found in AP matrices.")
  cohs <- as.integer(coh_keep)
  year <- rep(yrs, each = length(cohs))
  cohort <- rep(cohs, times = length(yrs))
  age <- year - cohort
  keep <- age >= 0 & age <= 99
  year <- year[keep]; cohort <- cohort[keep]; age <- age[keep]
  cell <- (col_of[match(year, yrs)] - 1) * nrow(mb$m_popAP) + age + 1
  agegroups <- c("12-17", "18-24", "25-44", "45-64", "65p", "18-99")
  agel <- c(12, 18, 25, 45, 65, 18)
  ageu <- c(17, 24, 44, 64, 99, 99)
  group_rows <- lapply(seq_along(agegroups), function(k) (agel[k]:ageu[k]) + 1)
  g_year <- rep(yrs, times = length(agegroups))
  g_age <- rep(agegroups, each = length(yrs))
  group_ord <- order(match(g_year, yrs), match(g_age, agegroups))
  res_labels <- data.frame(year = c(year, g_year[group_ord]), age = c(as.character(age), g_age[group_ord]),
                           cohort = c(as.character(cohort), rep("ALL", length(g_year))),
                           policy_year = policyyear, stringsAsFactors = FALSE)
  results_ord <- order(res_labels$cohort, res_labels$age, res_labels$year)
  res_labels <- res_labels[results_ord, ]
  rownames(res_labels) <- NULL

  # The same cells as integer positions, for tcp_kernel(keep = ...).
  group_lo <- vapply(group_rows, min, numeric(1)); group_hi <- vapply(group_rows, max, numeric(1))
  stopifnot(all(lengths(group_rows) == group_hi - group_lo + 1))
  keep <- list(cell = as.integer(cell), col = as.integer(col_of), grp_lo = as.integer(group_lo),
               grp_hi = as.integer(group_hi), coh = match(coh_keep, colnames(p$male_base_mort_obj$m_SAD_AC)))

  rows <- list(coh_keep = coh_keep, long_keep = long_keep, all_ord = all_ord, all_keep = all_keep,
               col_of = col_of, cell = cell, group_rows = group_rows, group_ord = group_ord,
               results_ord = results_ord, keep = keep,
               labels = list(deaths = mort_labels, lyg = mort_labels, results = res_labels))
  assign(key, list(shape = shape, rows = rows), envir = .tcp_rows_memo)
  rows
}

# A tcp_tables() table as the data frame generate_TCPoutput() returns (policy_year last).
tcp_table_df <- function(tab) {
  lab <- tab$labels
  df <- lab[setdiff(names(lab), "policy_year")]
  for (cl in colnames(tab$values)) df[[cl]] <- tab$values[, cl]
  df$policy_year <- lab$policy_year
  df
}


#===============================================================================
# Cigarette Tax
#===============================================================================

tax_effectCalculation <- function(initprice, tax,
                                  startbc = 1908, endyear = 2200, policyYear,
                                  inidecay = 0.0, cesdecay = 0.2, iniagemod = 1, cesagemod = 1) {
  ages <- 0:99
  periods <- startbc:endyear
  cess_elasticities <- c(rep(0, 10), rep(-2.00, 90))
  init_elasticities <- c(rep(0, 10), rep(-0.4, 8), rep(-0.3, 7), rep(-0.2, 20), rep(0, 55))

  newprice <- initprice + tax
  pricechange <- (newprice - initprice) / ((newprice + initprice) / 2)

  m.initiation.effect <- matrix(1, nrow = length(ages), ncol = length(periods))
  m.cessation.effect  <- matrix(1, nrow = length(ages), ncol = length(periods))
  colnames(m.initiation.effect) <- colnames(m.cessation.effect) <- as.character(periods)

  post <- which(periods >= policyYear)
  timeSincePolicy <- periods[post] - policyYear
  m.initiation.effect[, post] <- 1 - (-pricechange * init_elasticities)
  m.cessation.effect[, post] <- 1 + outer(-pricechange * cess_elasticities, (1 - cesdecay)^timeSincePolicy)

  list(m.initiation.effect = m.initiation.effect,
       m.cessation.effect  = m.cessation.effect)
}


# Byte-compile this file's functions now (R would otherwise compile each on first use), so forked
# workers inherit them compiled instead of each compiling them again. Loaded from a compiled file
# (source_compiled() in packages.R) they already are.
if (!any(grepl("^<bytecode", utils::capture.output(print(tax_effectCalculation))))) {
  for (.f in c(lsf.str(environment(), all.names = TRUE))) {
    assign(.f, compiler::cmpfun(get(.f, envir = environment(), inherits = FALSE)), envir = environment())
  }
  rm(.f)
}
