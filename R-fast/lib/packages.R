# Makes sure the R packages a script needs are installed: any that are missing are installed from
# CRAN the first time the script runs. Packages are not attached; scripts call library() for the
# ones they use unqualified.
#
#   use_packages(c("Rcpp", "readr", "yaml"))

use_packages <- function(pkgs) {
  # Found on the library path, without loading it (requireNamespace() loads it: readr ~0.2 s).
  installed <- function(p) vapply(p, function(x) nzchar(system.file(package = x)), logical(1))
  missing <- pkgs[!installed(pkgs)]
  if (!length(missing)) return(invisible(TRUE))
  repos <- getOption("repos")
  if (is.null(repos) || !nzchar(repos["CRAN"]) || identical(unname(repos["CRAN"]), "@CRAN@")) {
    repos <- c(CRAN = "https://cloud.r-project.org")
  }
  message("Installing missing R packages: ", paste(missing, collapse = ", "))
  install.packages(missing, repos = repos)
  still <- missing[!installed(missing)]
  if (length(still)) stop("Could not install R packages: ", paste(still, collapse = ", "))
  invisible(TRUE)
}

# source() through a byte-compiled copy (compiler::cmpfile()) kept in the user cache, so the
# functions run compiled from the first call. Without it R compiles each function on first use,
# in every forked worker again (~0.4 s per worker for run_tax_grid.R). The copy is keyed by the
# file's md5 and the R version and rebuilt when either changes; on any error the file is source()d.
source_compiled <- function(path, envir = globalenv(), cache_dir = tools::R_user_dir("tcp_fast", "cache")) {
  ok <- tryCatch({
    dir <- file.path(cache_dir, "bytecode")
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    stem <- sub("\\.R$", "", basename(path))
    rc <- file.path(dir, sprintf("%s-%s-%s.Rc", stem, unname(tools::md5sum(path)), getRversion()))
    if (!file.exists(rc)) {
      unlink(list.files(dir, sprintf("^%s-[0-9a-f]{32}-.*\\.Rc$", stem), full.names = TRUE))
      tmp <- tempfile(stem, dir, ".Rc")
      utils::capture.output(compiler::cmpfile(path, tmp, verbose = FALSE))  # it prints "saving to file"
      file.rename(tmp, rc)
    }
    compiler::loadcmp(rc, envir = envir)
    TRUE
  }, error = function(e) FALSE)
  if (!ok) sys.source(path, envir = envir)
  invisible(ok)
}
