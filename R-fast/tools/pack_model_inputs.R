# Packs the model's state inputs (the .RData files under inputs.data_dir/state_inputs, ~931 MB for
# 51 states) into one small file the model reads instead (lib/model_inputs.R describes the format):
#   <out>/state_inputs.rds   every state, ~5 MB at the default step
#   <out>/manifest.json      source files (md5), step, sizes and the round-trip accuracy
# Every state is checked as it is packed: the _AP inputs must equal the sheared _AC inputs, former
# smoker mortality must lie between never and current smoker mortality, and the decoded values must
# be within the step of the originals.
#
# usage: Rscript R-fast/tools/pack_model_inputs.R [--data-dir=<folder holding state_inputs/>]
#          [--out=data/model_inputs] [--step=1e-4] [--workers=6]
#   --step: relative precision of the stored values (1e-4: within 0.005%; on the 2025 inputs, the
#   tax outputs stay within 0.015% of runs on the .RData files, 99.7% of them to 4 significant figures).
fast_dir <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))))
repo <- dirname(fast_dir)
source(file.path(fast_dir, "lib", "packages.R"))
use_packages(c("usmap", "yaml", "jsonlite"))
suppressMessages(library(parallel))
source(file.path(fast_dir, "lib", "config.R"))
source(file.path(fast_dir, "lib", "model_inputs.R"))

settings <- read_settings(file.path(fast_dir, "config.yml"))
data_dir <- normalizePath(settings$get("inputs", "data_dir", type = "path", required = TRUE))
out <- settings$get("pack", "out", type = "path", default = file.path(repo, "data", "model_inputs"))
step <- settings$get("pack", "step", type = "nums", default = 1e-4)
workers <- settings$get("pack", "workers", type = "int", default = min(6, detectCores(), na.rm = TRUE))

fips <- sort(sub("^p\\.mort_(..)\\.RData$", "\\1", list.files(file.path(data_dir, "state_inputs", "mort_rates"), "^p\\.mort_..\\.RData$")))
abbr <- setNames(usmap::statepop$abbr, usmap::statepop$fips)[fips]
if (anyNA(abbr)) stop("unknown state FIPS: ", paste(fips[is.na(abbr)], collapse = ", "))
message(sprintf("packing %d states from %s (step %g)", length(fips), data_dir, step))

t0 <- Sys.time()
res <- mclapply(fips, function(f) {
  e <- mi_load_rdata(data_dir, f)
  D <- mi_extract(e)
  enc <- mi_encode(D, step)
  payload <- enc$payload
  # Round trip: largest relative error of each input (YSQ: of its excess over NS, CS - NS).
  R <- mi_decode(payload, enc$ysq, step)
  err <- sapply(c("M", "F"), function(g) {
    d <- D[[g]]; r <- R[[g]]
    rel <- function(a, b) { ok <- !is.na(a) & a != 0; max(abs(b[ok] - a[ok]) / a[ok], 0) }
    ex <- as.vector(d$CS - d$NS); has <- which(abs(ex) > 0)
    ysq_ex <- max(abs(matrix(r$YSQ - d$YSQ, ncol = mi_nysq)[has, ]) / ex[has], 0)
    c(sapply(setNames(nm = mi_log_keys), function(k) rel(d[[k]], r[[k]])), YSQ = rel(d$YSQ, r$YSQ), YSQ_excess = ysq_ex)
  })
  err <- apply(err, 1, max)
  zeros_ok <- all(sapply(c("M", "F"), function(g) all(sapply(mi_log_keys, function(k) identical(which(D[[g]][[k]] == 0), which(R[[g]][[k]] == 0))))))
  tmp <- tempfile(); writeBin(payload, tmp); md5 <- unname(tools::md5sum(tmp)); unlink(tmp)
  list(fips = f, payload = payload, ysq = enc$ysq, md5 = md5, dimnames = mi_dimnames(e), err = err, zeros_ok = zeros_ok,
       src = setNames(unname(tools::md5sum(mi_rdata_files(data_dir, f))), sub(".*state_inputs/", "state_inputs/", mi_rdata_files(data_dir, f))),
       src_bytes = sum(file.size(mi_rdata_files(data_dir, f))))
}, mc.cores = workers)
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) stop("packing failed for ", paste(abbr[bad], collapse = ", "), ":\n", res[bad][[1]])
names(res) <- abbr

# Checks over all states: same object names everywhere, zeros kept, errors within the step.
dn <- res[[1]]$dimnames
for (st in names(res)) if (!identical(res[[st]]$dimnames, dn)) stop(st, ": object names differ from ", names(res)[1])
if (!all(vapply(res, `[[`, TRUE, "zeros_ok"))) stop("zeros not kept")
err <- do.call(rbind, lapply(res, `[[`, "err"))
limit <- c(setNames(rep(expm1(step / 2) * (1 + 1e-9), length(mi_log_keys)), mi_log_keys),
           YSQ = 2 * step, YSQ_excess = Inf)   # YSQ_excess: reported only (large where CS - NS is tiny)
over <- sweep(err, 2, limit[colnames(err)], ">")
if (any(over)) stop("round-trip error over the step: ", paste(names(which(rowSums(over) > 0)), collapse = ", "))

# The YSQ shares of every state, one xz stream per sex (many states share exact values), checked
# to decode to the same integers.
t1 <- Sys.time()
ysq <- mclapply(c(M = "M", F = "F"), function(g) {
  ints <- unlist(lapply(res, function(r) r$ysq[[g]]), use.names = FALSE)
  payload <- mi_xz(ints)
  if (!identical(mi_unxz(payload, length(ints)), ints)) stop("YSQ stream ", g, " does not decode to its integers")
  tmp <- tempfile(); writeBin(payload, tmp); md5 <- unname(tools::md5sum(tmp)); unlink(tmp)
  list(md5 = md5, payload = payload)
}, mc.cores = 2)
if (any(vapply(ysq, inherits, TRUE, "try-error"))) stop(Filter(function(v) inherits(v, "try-error"), ysq)[[1]])
message(sprintf("YSQ streams: %.2f MB (%.0fs)", sum(vapply(ysq, function(s) length(s$payload), 1)) / 1e6,
                as.numeric(difftime(Sys.time(), t1, units = "secs"))))

x <- list(format = mi_format, version = mi_version, step = step, ages = mi_ages, cohorts = mi_cohorts,
          ysq_years = mi_nysq, dimnames = dn,
          states = lapply(res, function(r) list(fips = r$fips, md5 = r$md5, payload = r$payload)),
          ysq = ysq)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
rds <- file.path(out, "state_inputs.rds")
saveRDS(x, rds, compress = FALSE)

bytes <- vapply(res, function(r) length(r$payload), 1)
src_bytes <- sum(vapply(res, `[[`, 1, "src_bytes"))
manifest <- list(
  format = mi_format, version = mi_version, file = basename(rds),
  created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), packer = "tcp-model-code R-fast/tools/pack_model_inputs.R",
  step = step, states = length(res), bytes = file.size(rds), sourceBytes = src_bytes,
  stateBytes = list(min = min(bytes), max = max(bytes), note = "each state's payload without YSQ"),
  ysqBytes = lapply(ysq, function(s) length(s$payload)),
  roundTrip = list(maxRelativeError = as.list(signif(apply(err, 2, max), 4)),
                   note = "YSQ_excess: error of former smoker mortality as a share of the current smoker excess (CS - NS)"),
  sources = lapply(res, function(r) as.list(r$src)))
writeLines(jsonlite::toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(out, "manifest.json"))
message(sprintf("%s: %.2f MB (%d states, %.0f-%.0f KB each without YSQ; source %.0f MB, %.0fx smaller), %.0fs",
                rds, file.size(rds) / 1e6, length(res), min(bytes) / 1e3, max(bytes) / 1e3, src_bytes / 1e6,
                src_bytes / file.size(rds), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
message("largest relative error after decoding: ",
        paste(sprintf("%s %.2g", colnames(err), apply(err, 2, max)), collapse = ", "))
