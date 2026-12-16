# Run with Rscript or source this file from RStudio.
# Add --rebuild-inputs to regenerate the state input files first.

source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
runner_file <- if (length(source_files)) {
  source_files[[length(source_files)]]
} else if (length(file_arg)) {
  sub("^--file=", "", file_arg[1])
} else {
  file.path("02_code", "tax-model", "run_all.R")
}
runner_file <- normalizePath(runner_file, mustWork = TRUE)
repo_root <- dirname(dirname(dirname(runner_file)))
setwd(repo_root)

args <- commandArgs(trailingOnly = TRUE)
scripts <- c("03_revenue_model.R", "04_state_validation.R", "05_projection.R",
             "06_manuscript.R", "07_uncertainty_analysis.R")
if ("--rebuild-inputs" %in% args) scripts <- c("01_state_process.R", scripts)

rscript <- file.path(R.home("bin"), "Rscript")
for (script in scripts) {
  path <- file.path("02_code", "tax-model", script)
  message("Running ", path)
  status <- system2(rscript, args = shQuote(path))
  if (status != 0L) stop("Pipeline stopped at ", path, call. = FALSE)
}
